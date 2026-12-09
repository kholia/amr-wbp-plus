#include "../include/amrwbplus_decoder.h"
#include "../include/amr_plus.h"
#include "../lib_amr/dec_if.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

struct AMRWBPlusDecoder {
	Decoder_State_Plus plus;
	void *wb;
	int previous_extension;
	int previous_scale;
	int previous_channels;
	float left[L_FRAME_FSMAX];
	float right[L_FRAME_FSMAX];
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
		D_IF_exit( decoder->wb );
	decoder->wb = NULL;
	decoder->previous_extension = -1;
}

void amrwbplus_decoder_destroy( AMRWBPlusDecoder *decoder )
{
	if( decoder ) {
		amrwbplus_decoder_reset( decoder );
		free( decoder );
	}
}

static int16_t pcm_sample( float sample )
{
	if( !isfinite( sample ) )
		return 0;
	sample += sample >= 0 ? 0.5 : -0.5;
	if( sample > 32767 )
		return 32767;
	if( sample < -32767 )
		return -32767;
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
		decoder->wb = D_IF_init();
		if( !decoder->wb )
			return AMRWBPLUS_OUT_OF_MEMORY;
	}
	if( decoder->previous_extension == 1 )
		copy_decoder_state( &decoder->plus, decoder->wb, 1 );

	speech[0] = ( type << 3 ) | 4;
	memcpy( speech + 1, data + 2, bytes - 1 );
	D_IF_decode( decoder->wb, speech, decoder->pcm, _good_frame );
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
	int bad_frame[4] = { 0 };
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
		mode = miMode[2 * ( type - 24 )];
		stereo = miMode[2 * ( type - 24 ) + 1];
	}

	bit_count = get_nb_bits( 1, mode, stereo );
	bytes = 2 + bit_count / 8;
	if( size < (size_t)bytes )
		return AMRWBPLUS_INVALID_DATA;
	for( int i = 0; i < bit_count; i++ )
		serial[i] = ( data[2 + i / 8] >> ( 7 - i % 8 ) ) & 1;

	channels = scale || stereo >= 0 ? 2 : 1;
	if( decoder->previous_extension < 0 ) {
		init_decoder_amrwb_plus( &decoder->plus, 2, scale, 1 );
	}
	else if( decoder->previous_extension == 0 ) {
		copy_decoder_state( &decoder->plus, decoder->wb, 0 );
		init_decoder_amrwb_plus( &decoder->plus, 2, scale, 0 );
		init_decoder_stereo_x( &decoder->plus );
	}
	else {
		if( scale != decoder->previous_scale )
			init_decoder_amrwb_plus( &decoder->plus, 2, scale, 0 );
		if( channels == 2 && decoder->previous_channels == 1 )
			init_decoder_stereo_x( &decoder->plus );
	}

	samples = decoder_amrwb_plus( mode, serial, bad_frame,
	    scale ? L_FRAME48k : L_FRAME24k, channels, decoder->right,
	    decoder->left, &decoder->plus, scale, stereo, 0, scale );
	if( samples <= 0 || samples > L_FRAME_FSMAX ) {
		amrwbplus_decoder_reset( decoder );
		return AMRWBPLUS_DECODE_ERROR;
	}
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
	return decode_plus( decoder, data, size, type, isfIndex[scale_index], frame );
}
