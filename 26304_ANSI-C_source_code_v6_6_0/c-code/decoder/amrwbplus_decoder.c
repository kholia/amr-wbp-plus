#include "../include/amrwbplus_decoder.h"
#ifdef AMRWBPLUS_FIXED_POINT
#include "amr_plus_fx.h"
#include "basic_op.h"
#include "dec_if_fx.h"
typedef Decoder_State_Plus_fx PlusDecoderState;
typedef Word16 PlusSample;
typedef Word16 FrameErasure;
#define wb_init D_IF_init_fx
#define wb_exit D_IF_exit_fx
#define wb_decode D_IF_decode_fx
#define plus_init Init_decoder_amrwb_plus
#define plus_init_stereo Init_decoder_stereo_x
#define plus_decode Decoder_amrwb_plus
#define copy_state Copy_decoder_state
#define mode_table miMode_fx
#define scale_table isfIndex_fx
#else
#include "../include/amr_plus.h"
#include "../lib_amr/dec_if.h"
#include <math.h>
typedef Decoder_State_Plus PlusDecoderState;
typedef float PlusSample;
typedef int FrameErasure;
#define wb_init D_IF_init
#define wb_exit D_IF_exit
#define wb_decode D_IF_decode
#define plus_init init_decoder_amrwb_plus
#define plus_init_stereo init_decoder_stereo_x
#define plus_decode decoder_amrwb_plus
#define copy_state copy_decoder_state
#define mode_table miMode
#define scale_table isfIndex
#endif
#include <stdlib.h>
#include <string.h>

struct AMRWBPlusDecoder {
	PlusDecoderState plus;
	void *wb;
	int previous_extension;
	int previous_scale;
	int previous_channels;
	PlusSample left[L_FRAME_FSMAX];
	PlusSample right[L_FRAME_FSMAX];
	int16_t pcm[2 * L_FRAME_FSMAX];
};

extern const UWord8 block_size[];

AMRWBPlusDecoder *amrwbplus_decoder_create( void )
{
	AMRWBPlusDecoder *decoder = calloc( 1, sizeof( *decoder ) );
	if( decoder )
		decoder->previous_extension = -1;
	return decoder;
}

void amrwbplus_decoder_reset( AMRWBPlusDecoder *decoder )
{
	if( decoder->wb )
		wb_exit( decoder->wb );
	decoder->wb = NULL;
	decoder->previous_extension = -1;
#ifdef AMRWBPLUS_FIXED_POINT
	memset( &decoder->plus, 0, sizeof( decoder->plus ) );
#endif
}

void amrwbplus_decoder_destroy( AMRWBPlusDecoder *decoder )
{
	if( decoder ) {
		amrwbplus_decoder_reset( decoder );
		free( decoder );
	}
}

static int16_t pcm_sample( PlusSample sample )
{
#ifndef AMRWBPLUS_FIXED_POINT
	if( !isfinite( sample ) )
		return 0;
	sample += sample >= 0 ? 0.5 : -0.5;
	if( sample > 32767 )
		return 32767;
	if( sample < -32767 )
		return -32767;
#endif
	return (int16_t)sample;
}

static int decode_wb( AMRWBPlusDecoder *decoder, const uint8_t *data,
    size_t size, unsigned type, AMRWBPlusFrame *frame )
{
	uint8_t speech[NB_SERIAL_MAX];
	size_t bytes = block_size[type];

	if( size < bytes + 1 )
		return AMRWBPLUS_INVALID_DATA;
	if( !decoder->wb ) {
		decoder->wb = wb_init();
		if( !decoder->wb )
			return AMRWBPLUS_OUT_OF_MEMORY;
	}
	if( decoder->previous_extension == 1 )
		copy_state( &decoder->plus, decoder->wb, 1 );

	speech[0] = ( type << 3 ) | 4;
	memcpy( speech + 1, data + 2, bytes - 1 );
	wb_decode( decoder->wb, speech, decoder->pcm, _good_frame );
	decoder->previous_extension = 0;
	frame->pcm = decoder->pcm;
	frame->samples = L_FRAME16k;
	frame->channels = 1;
	frame->sample_rate = 16000;
	return bytes + 1;
}

static int decode_plus( AMRWBPlusDecoder *decoder, const uint8_t *data,
    size_t size, unsigned type, int scale, AMRWBPlusFrame *frame )
{
	static const short characterized_core[] = { 2, 2, 7, 5 };
	static const short characterized_stereo[] = { -1, 6, -1, 7 };
	/* High-band parsing can address the serial bits before the payload. */
	short bits[NBITS_BWE / 4 + NBITS_MAX] = { 0 };
	short *serial = bits + NBITS_BWE / 4;
	FrameErasure bad_frame[4] = { 0 };
	int mode, stereo, bit_count, bytes, channels, samples;

	if( type < 16 ) {
		mode = characterized_core[type - 10];
		stereo = characterized_stereo[type - 10];
	}
	else if( type < 24 ) {
		mode = type - 16;
		stereo = -1;
	}
	else {
		mode = mode_table[2 * ( type - 24 )];
		stereo = mode_table[2 * ( type - 24 ) + 1];
	}

	bit_count = get_nb_bits( 1, mode, stereo );
	bytes = 2 + bit_count / 8;
	if( size < (size_t)bytes )
		return AMRWBPLUS_INVALID_DATA;
	for( int i = 0; i < bit_count; i++ )
		serial[i] = ( data[2 + i / 8] >> ( 7 - i % 8 ) ) & 1;

	channels = scale || stereo >= 0 ? 2 : 1;
	if( decoder->previous_extension < 0 ) {
		plus_init( &decoder->plus, 2, scale, 1 );
	}
	else if( decoder->previous_extension == 0 ) {
		copy_state( &decoder->plus, decoder->wb, 0 );
		plus_init( &decoder->plus, 2, scale, 0 );
		plus_init_stereo( &decoder->plus );
	}
	else {
		if( scale != decoder->previous_scale )
			plus_init( &decoder->plus, 2, scale, 0 );
		if( channels == 2 && decoder->previous_channels == 1 )
			plus_init_stereo( &decoder->plus );
	}

	samples = plus_decode( mode, serial, bad_frame,
	    scale ? L_FRAME48k : L_FRAME24k, channels, decoder->right,
	    decoder->left, &decoder->plus, scale, stereo, 0, scale );
	if( samples <= 0 || samples > L_FRAME_FSMAX ) {
		amrwbplus_decoder_reset( decoder );
		return AMRWBPLUS_DECODE_ERROR;
	}
#ifdef AMRWBPLUS_FIXED_POINT
	/* Apply the fixed-point decoder's output exponent before interleaving. */
	Word16 shift = negate( decoder->plus.Old_Q_syn );
	Scale_sig( decoder->right, samples, shift );
	if( channels == 2 )
		Scale_sig( decoder->left, samples, shift );
#endif
	for( int i = 0; i < samples; i++ ) {
		if( channels == 2 )
			decoder->pcm[i * 2] = pcm_sample( decoder->left[i] );
		decoder->pcm[i * channels + channels - 1] = pcm_sample( decoder->right[i] );
	}

	decoder->previous_extension = 1;
	decoder->previous_scale = scale;
	decoder->previous_channels = channels;
	frame->pcm = decoder->pcm;
	frame->samples = samples;
	frame->channels = channels;
	frame->sample_rate = scale ? 48000 : 24000;
	return bytes;
}

int amrwbplus_decode_unit( AMRWBPlusDecoder *decoder,
    const uint8_t *data, size_t size, AMRWBPlusFrame *frame )
{
	unsigned type, scale_index;

	if( !decoder || !frame || !data || size < 2 )
		return AMRWBPLUS_INVALID_DATA;
	type = data[0];
	scale_index = data[1];
	if( type > 47 || scale_index > 13 )
		return AMRWBPLUS_INVALID_DATA;
	if( type < 16 ) {
		if( scale_index != 0 && scale_index != 8 )
			return AMRWBPLUS_INVALID_DATA;
		if( type <= 9 || ( type >= 14 && decoder->previous_extension == 0 ) )
			return decode_wb( decoder, data, size, type, frame );
		if( type >= 14 )
			return AMRWBPLUS_INVALID_DATA;
	}
	else if( scale_index == 0 ) {
		return AMRWBPLUS_INVALID_DATA;
	}
	return decode_plus( decoder, data, size, type, scale_table[scale_index], frame );
}
