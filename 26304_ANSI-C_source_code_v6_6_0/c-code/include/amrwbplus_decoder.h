#ifndef AMRWBPLUS_DECODER_H
#define AMRWBPLUS_DECODER_H

#include <stddef.h>
#include <stdint.h>

#if defined( __GNUC__ )
#define AMRWBPLUS_API __attribute__( ( visibility( "default" ) ) )
#else
#define AMRWBPLUS_API
#endif

typedef struct AMRWBPlusDecoder AMRWBPlusDecoder;

typedef struct AMRWBPlusFrame {
	const int16_t *pcm; /* interleaved, valid until the next decoder call */
	int samples;      /* samples per channel */
	int channels;
	int sample_rate;
} AMRWBPlusFrame;

enum {
	AMRWBPLUS_INVALID_DATA = -1,
	AMRWBPLUS_OUT_OF_MEMORY = -2,
	AMRWBPLUS_DECODE_ERROR = -3
};

AMRWBPLUS_API AMRWBPlusDecoder *amrwbplus_decoder_create( void );
AMRWBPLUS_API void amrwbplus_decoder_reset( AMRWBPlusDecoder *decoder );
AMRWBPLUS_API void amrwbplus_decoder_destroy( AMRWBPlusDecoder *decoder );

/* Decode one TS 26.290 storage unit from a sawp sample. Returns bytes
 * consumed, or a negative error code. A sample can contain several units. */
AMRWBPLUS_API int amrwbplus_decode_unit( AMRWBPlusDecoder *decoder,
    const uint8_t *data, size_t size, AMRWBPlusFrame *frame );

#endif
