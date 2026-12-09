#ifdef AMRWBPLUS_FIXED_POINT
#include "amr_plus_fx.h"
#include "wbplus3gplib.h"
typedef Word16 FrameErasure;
static const short *const mode_table = miMode_fx;
static const short *const isf_table = isfIndex_fx;
#else
#include "../include/amr_plus.h"
#include "../include/wbplus3gplib.h"
typedef int FrameErasure;
static const short *const mode_table = miMode;
static const short *const isf_table = isfIndex;
#endif
#include "ISOMovies.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define VENDOR MP4_FOUR_CHAR_CODE( 'e', 'r', 'i', 'c' )
#define FILETYPE_VERSION 256
#define MAX_FRAME_SIZE ( 2 + 4 * 80 ) // Operation code 47

// Track types returned by FindWBPlusTrack.
#define MP4NewTrackIsAWB 0x10
#define MP4NewTrackIsAMRWP 0x200

static const u32 TsTicks[] = { 2880, 2560, 2304, 2160, 1920, 1728, 1536, 1440, 1280, 1152, 1080, 1024, 960 };
extern const UWord8 block_size[];

static MP4Handle SampleDataHandle;
static MP4Handle SampleSizeHandle;
static MP4Handle SampleDurationHandle;
static MP4Movie  moov;
static MP4Track  trak;
static MP4Media  media;

static u32            SampleSize;
static unsigned char *pSampleData;
static MP4TrackReader Reader;
static int            isAMRWBFileFormat;

static void Dispose3GPWriter( void )
{
	if( SampleDataHandle )
		MP4DisposeHandle( SampleDataHandle );
	if( SampleSizeHandle )
		MP4DisposeHandle( SampleSizeHandle );
	if( SampleDurationHandle )
		MP4DisposeHandle( SampleDurationHandle );
	if( moov )
		MP4DisposeMovie( moov );

	SampleDataHandle = NULL;
	SampleSizeHandle = NULL;
	SampleDurationHandle = NULL;
	moov = NULL;
	trak = NULL;
	media = NULL;
}

static MP4Err Create3GP( int isAMRWB )
{
	MP4Handle sampleEntry = NULL;
	u32       timeScale = isAMRWB ? 16000 : 72000;
	MP4Err    err;

	err = New3GPPMovie( &moov, 6 );
	if( err )
		goto bail;
	err = ISOSetMovieBrand( moov, ISO3GP6Brand, FILETYPE_VERSION );
	if( err )
		goto bail;
	if( isAMRWB ) {
		err = ISOSetMovieCompatibleBrand( moov, ISO3GP5Brand );
		if( err )
			goto bail;
		err = ISOSetMovieCompatibleBrand( moov, ISO3GP4Brand );
		if( err )
			goto bail;
	}

	err = MP4NewMovieTrack( moov, MP4NewTrackIsAudio, &trak );
	if( err )
		goto bail;
	err = MP4NewTrackMedia( trak, &media, MP4AudioHandlerType, timeScale, NULL );
	if( err )
		goto bail;
	err = MP4BeginMediaEdits( media );
	if( err )
		goto bail;
	err = MP4SetMediaLanguage( media, "und" );
	if( err )
		goto bail;

	err = MP4NewHandle( 0, &sampleEntry );
	if( err )
		goto bail;
	if( isAMRWB )
		err = ISONewAMRSampleDescription( trak, sampleEntry, 1, 1, VENDOR, 0, 0x01ff, 0, 1 );
	else
		err = ISONewAMRWPSampleDescription( trak, sampleEntry, 1, VENDOR, 0 );
	if( err )
		goto bail;
	// Install the sample description before appending samples.
	err = MP4AddMediaSamples( media, NULL, 0, NULL, NULL, sampleEntry, NULL, NULL );
	if( err )
		goto bail;

	err = MP4NewHandle( 0, &SampleDataHandle );
	if( err )
		goto bail;
	err = MP4NewHandle( sizeof( u32 ), &SampleSizeHandle );
	if( err )
		goto bail;
	err = MP4NewHandle( sizeof( u32 ), &SampleDurationHandle );

bail:
	if( sampleEntry )
		MP4DisposeHandle( sampleEntry );
	if( err )
		Dispose3GPWriter();
	return err;
}

MP4Err Create3GPAMRWBPlus( void )
{
	return Create3GP( 0 );
}

MP4Err Create3GPAMRWB( void )
{
	return Create3GP( 1 );
}

void FormatSuperFrame( EncoderConfig conf, short *Serial, int length, unsigned char *Frame, int *FrameSize )
{

	unsigned char *ptr;
	short *        Sptr;
	unsigned char  byte;
	int            i, j, k;

	ptr = Frame;
	*FrameSize = 0;
	/* write into the bitstream */
	byte = (unsigned char)conf.mode_index;
	*ptr++ = byte;
	*FrameSize = *FrameSize + 1;

	byte = (unsigned char)( conf.fscale_index & 0x1F );
	*ptr++ = byte;
	*FrameSize = *FrameSize + 1;
	for( i = 0; i < 4; i++ ) {
		Sptr = &Serial[i * ( length / 4 )];
		for( j = 0; j < length / 4 / 8; j++ ) {
			byte = 0;
			for( k = 0; k < 8; k++, Sptr++ ) {
				byte <<= 1;
				if( *Sptr != 0 )
					byte += 1;
			}

			*ptr++ = byte;
			*FrameSize = *FrameSize + 1;
		}
	}
}

void FormatAMRWBFrame( unsigned char *serial, short length, unsigned char *Frame, int *FrameSize )
{
	unsigned char *ptc_serial, *ptc_serial_old, ctemp;
	short          i;
	unsigned char  mode;
	ptc_serial = (unsigned char *)serial;
	ptc_serial_old = (unsigned char *)serial - 1;

	*Frame = ( *serial >> 3 ) << 2;
	*FrameSize = length;

	/* erease IF2 Header -> left shift 5 bits */
	for( i = 0; i < length - 1; i++ ) {
		ctemp = (unsigned char)( *ptc_serial & 0x7 ) << 5; /* save 3 lsb */
		ptc_serial++;
		ptc_serial_old++;
		ctemp += ( (unsigned char)( *ptc_serial & 0xF8 ) >> 3 ); /* save 5 msb */
		*ptc_serial_old = ctemp;
	}
	ptc_serial_old++;
	*ptc_serial_old = (unsigned char)( *ptc_serial & 0x7 ) << 5; /* save 3 lsb */

	for( i = 0; i < length; i++ ) {
		Frame[i + 1] = serial[i];
	}
}

MP4Err WriteSamplesAMRWBPlus( EncoderConfig conf, void *serial, int length )
{
	unsigned char frame[MAX_FRAME_SIZE];
	int           frameSize;
	u32           duration;
	MP4Err        err;

	if( conf.extension ) {
		int fscaleIndex = conf.fscale_index;
		if( conf.bc || length <= 0 || length > ( MAX_FRAME_SIZE - 2 ) * 8 ||
		    length % 32 != 0 || fscaleIndex < 0 ||
		    fscaleIndex > (int)( sizeof( TsTicks ) / sizeof( TsTicks[0] ) ) ) {
			err = MP4BadParamErr;
			goto bail;
		}
		// Characterized modes can use an implicit 25.6 kHz internal rate.
		if( fscaleIndex == 0 )
			fscaleIndex = 8;
		duration = 4 * TsTicks[fscaleIndex - 1];
		FormatSuperFrame( conf, serial, length, frame, &frameSize );
	}
	else {
		if( length <= 0 || length > MAX_FRAME_SIZE - !conf.bc ) {
			err = MP4BadParamErr;
			goto bail;
		}
#ifdef IF2
		FormatAMRWBFrame( serial, length, frame + !conf.bc, &frameSize );
#else
		frameSize = length;
		memcpy( frame + !conf.bc, serial, frameSize );
#endif
		if( conf.bc ) {
			duration = 320;
		}
		else {
			frame[0] = frame[1] >> 3;
			frame[1] = 0;
			frameSize++;
			duration = 1440;
		}
	}

	err = MP4SetHandleSize( SampleDataHandle, frameSize );
	if( err )
		goto bail;
	memcpy( *SampleDataHandle, frame, frameSize );
	*(u32 *)*SampleSizeHandle = frameSize;
	*(u32 *)*SampleDurationHandle = duration;
	err = MP4AddMediaSamples( media, SampleDataHandle, 1, SampleDurationHandle, SampleSizeHandle, NULL, NULL, NULL );

bail:
	if( err )
		Dispose3GPWriter();
	return err;
}

MP4Err Close3GP( char *filename )
{
	MP4Err err;
	u64    duration;

	err = MP4EndMediaEdits( media );
	if( err )
		goto bail;
	err = MP4GetMediaDuration( media, &duration );
	if( err )
		goto bail;
	err = MP4InsertMediaIntoTrack( trak, 0, 0, duration, 1 );
	if( err )
		goto bail;
	err = MP4WriteMovieToFile( moov, filename );

bail:
	Dispose3GPWriter();
	return err;
}

MP4Err GetBrand( MP4Movie moov, int *isom_comp, int *rel4_comp, int *rel5_comp )
{
	MP4Err err;
	u32    brand, minorversion;
	u8     s1, s2, s3, s4;

	err = ISOGetMovieBrand( moov, &brand, &minorversion );
	if( err ) {
		fprintf( stderr, "\nMovie brand not specified\n" );
		return err;
	}

	s1 = ( brand >> 24 ) & 0xff;
	s2 = ( brand >> 16 ) & 0xff;
	s3 = ( brand >> 8 ) & 0xff;
	s4 = brand & 0xff;

	printf( "\nFile type brand '%c%c%c%c' minor version %i\n", s1, s2, s3, s4, minorversion );

	*rel4_comp = ( ISOIsMovieCompatibleBrand( moov, '3gp4' ) != 0 );
	*rel5_comp = ( ISOIsMovieCompatibleBrand( moov, '3gp5' ) != 0 );
	*isom_comp = ( ISOIsMovieCompatibleBrand( moov, 'isom' ) != 0 );

	printf( "Compatible brands: 'isom' (" );
	if( *isom_comp ) {
		printf( "yes" );
	}
	else {
		printf( "no" );
	}

	printf( ") '3gp4' (" );
	if( *rel4_comp ) {
		printf( "yes" );
	}
	else {
		printf( "no" );
	}
	printf( ") '3gp5' (" );

	if( *rel5_comp ) {
		printf( "yes" );
	}
	else {
		printf( "no" );
	}
	printf( ")\n" );

	return err;
}

MP4Err FindWBPlusTrack( MP4Movie moov, int TrackNumber, u32 *trackType )
{
	MP4Err    err;
	MP4Track  track;
	MP4Media  media;
	MP4Handle sampleDescriptionH;
	u32       handlerType;
	u32       sampleEntryAtomType;
	u32       timeScale;
	u32       trackID;
	u64       duration;
	u8        s1, s2, s3, s4;
	u8 *      q;

	err = MP4GetMovieIndTrack( moov, TrackNumber, &track );
	if( err )
		return err;

	err = MP4GetTrackMedia( track, &media );
	if( err )
		return err;

	// get track ID
	err = MP4GetTrackID( track, &trackID );
	if( err )
		return err;

	// get time scale and duration
	err = MP4GetMediaTimeScale( media, &timeScale );
	if( err )
		return err;

	err = MP4GetMediaDuration( media, &duration );
	if( err )
		return err;

	// get handler type
	err = MP4GetMediaHandlerDescription( media, &handlerType, NULL );
	if( err )
		return err;

	// get sample description
	err = MP4NewHandle( 0, &sampleDescriptionH );
	if( err )
		return err;

	err = MP4GetMediaSampleDescription( media, 1, sampleDescriptionH, NULL );
	if( err )
		return err;

	q = (u8 *)( 4 + *sampleDescriptionH );
	s1 = *q++;
	s2 = *q++;
	s3 = *q++;
	s4 = *q++;
	sampleEntryAtomType = ( s1 << 24 ) + ( s2 << 16 ) + ( s3 << 8 ) + s4;

	printf( "Track %i '%c%c%c%c' ", trackID, s1, s2, s3, s4 );

	err = MP4NotImplementedErr;

	if( handlerType == MP4AudioHandlerType ) {
		/* found an audio trak */
		if( sampleEntryAtomType == 'sawb' ) {

			*trackType = MP4NewTrackIsAWB;
			err = MP4NoErr;
		}
		else if( sampleEntryAtomType == 'sawp' ) {
			*trackType = MP4NewTrackIsAMRWP;
			err = MP4NoErr;
		}
	}
	printf( " Duration %.3fs  Time scale %d\n", (double)duration / timeScale, timeScale );

	MP4DisposeHandle( sampleDescriptionH );
	return err;
}

// MP4Err GetNextFrame3GP(short *extension, short *mode, short *st_mode, short *fst, void *serial, int init) {
MP4Err GetNextFrame3GP( short *tfi, FrameErasure *bfi, short *extension, short *mode, short *st_mode, short *fst, void *serial, int init )
{
	MP4Err err;
	u32    outSampleFlags;
	u32    outCTS;
	u32    outDTS;
	short *ptr;
	int    frame_size;
	int    mode_index, j, k;
	int    fscale_index, index;
	// int tfi, fst_index, nb_bits;
	int            fst_index, nb_bits;
	unsigned char  byte;
	unsigned char  ctemp;
	int            nb_bytes;
	int            i;
	unsigned char *ptc_serial, *ptc_serial_new;
	short *        pts_serial;

	if( SampleSize == 0 ) {
		// read in a new sample
		err = MP4TrackReaderGetNextAccessUnit( Reader, SampleDataHandle, &SampleSize, &outSampleFlags, &outCTS, &outDTS );
		if( err ) {
			// Dispose of the handles and exit
			ISODisposeTrackReader( Reader );
			MP4DisposeHandle( SampleDataHandle );
			return ( err );
		}

		pSampleData = ( *SampleDataHandle );
	}

	if( isAMRWBFileFormat ) {
		if( SampleSize == 0 )
			return MP4BadDataErr;
		mode_index = *pSampleData;
		mode_index = 15 & ( mode_index >> 3 );
		*tfi = 0;
		bfi[0] = mode_index == 14 || !( *pSampleData & 4 );
		*extension = 0;
		*st_mode = -1;
		*fst = 0;
		*mode = mode_index;

		if( !init ) {

			frame_size = block_size[*mode];
			if( !frame_size || SampleSize < frame_size )
				return MP4BadDataErr;

			ptc_serial = ( (unsigned char *)serial ); // leave 1 byte for mms header
			for( j = 0; j < frame_size; j++ ) {
				*ptc_serial++ = *pSampleData++;
				SampleSize--;
			}
			//

			// add IF2 header
		}
	}
	else {
		if( SampleSize < 2 )
			return MP4BadDataErr;
		// read mode index
		mode_index = *pSampleData++;
		SampleSize--;

		// read isf index
		fscale_index = *pSampleData++;
		SampleSize--;

		// get the mode and isf indices

		if( mode_index > 47 || mode_index < 0 ||     /* mode unknown */
		    mode_index == 14 || mode_index == 15 ||  /* Frame lost or ereased */
		    ( mode_index == 9 && *extension == 1 ) ) /* WB SID in WB+ frame */
		{
			*tfi = 0; // note

			/* If mode_index unknown, frame is ereased  or NO_DATA */
			if( mode_index == 14 ) {
				*mode = 14;
				bfi[0] = 1; // note
				bfi[1] = 1;
				bfi[2] = 1;
				bfi[3] = 1;
			}
			else {
				*mode = 15;
				bfi[0] = 0; // note
				bfi[1] = 0;
				bfi[2] = 0;
				bfi[3] = 0;
			}
		}
		else if( mode_index > 15 ) /* wb+ */
		{
			if( mode_index < 24 ) /* Mono mode only */
			{
				*mode = mode_index - 16;
				*st_mode = -1;
			}
			else {
				index = mode_index - 24;
				*mode = mode_table[2 * index];
				*st_mode = mode_table[2 * index + 1];
			}
			*extension = 1;

			// tfi = (fscale_index & 0xc0);
			// *tfi = (fscale_index & 0xc0);
			*tfi = 0; // note
			bfi[0] = 0;
			bfi[1] = 0;
			bfi[2] = 0;
			bfi[3] = 0;

			fst_index = ( fscale_index & 0x1F );
			if( fst_index < 1 )
				fst_index = 1; /* prevent isf < 0.5 */
			if( fst_index > (int)( sizeof( TsTicks ) / sizeof( TsTicks[0] ) ) )
				return MP4BadDataErr;
			*fst = isf_table[fst_index];
		}
		else { /* wb in wb+ file format */
			/* special AMR-WB+ modes */
			if( mode_index == 10 ) {
				*extension = 1;
				*mode = 2; /* 14m */
				*st_mode = -1;
			}
			else if( mode_index == 11 ) {
				*extension = 1;
				*mode = 2; /* 18s */
				*st_mode = 6;
			}
			else if( mode_index == 12 ) {
				*extension = 1;
				*mode = 7; /* 24m */
				*st_mode = -1;
			}
			else if( mode_index == 13 ) {
				*extension = 1;
				*mode = 5; /* 24s */
				*st_mode = 7;
			}
			else {
				*extension = 0;
				*mode = mode_index;
			}

			// tfi = (fscale_index & 0xc0);
			// *tfi = (fscale_index & 0xc0);
			*tfi = 0; // note
			bfi[0] = 0;
			bfi[1] = 0;
			bfi[2] = 0;
			bfi[3] = 0;
			fst_index = ( fscale_index & 0x1F );
			if( fst_index != 0 && fst_index != 8 ) {
				fprintf( stderr,
				    "Internal Sampling Frequency not supported with AMW WB "
				    "and caracterized WB+ modes " );
				exit( EXIT_FAILURE );
			}
			*fst = isf_table[fst_index];
		}

		if( init ) {
			SampleSize += 2;
			pSampleData -= 2;
		}
		else {
			if( *extension == 1 ) {
				// get the frame size in bytes
				nb_bits = get_nb_bits( *extension, *mode, *st_mode );
				frame_size = nb_bits / 8;
				if( SampleSize < frame_size )
					return MP4BadDataErr;

				ptr = (short *)serial;
				for( j = 0; j < frame_size; j++ ) {
					byte = *pSampleData++;
					SampleSize--;
					for( k = 0; k < 8; k++, ptr++ ) {
						*ptr = ( byte & (short)128 ) == (short)128;
						byte <<= 1;
					}
				}
			}
			else {
#ifdef IF2
				/* not implemented */
#else
				// nb_bits= NBITS_CORE_AMR_WB[*mode]/4;
				frame_size = block_size[*mode];
				if( !frame_size || SampleSize < frame_size - 1 )
					return MP4BadDataErr;

				ptc_serial = ( (unsigned char *)serial ) + 1; // leave 1 byte for mms header
				for( j = 0; j < frame_size - 1; j++ ) {
					*ptc_serial++ = *pSampleData++;
					SampleSize--;
				}

				ptc_serial = ( (unsigned char *)serial );
				*ptc_serial = ( *mode << 3 ) + 4;

#endif
			}
		}
	}
	return MP4NoErr;
}

/*
   Open a 3GP file for reading
*/
MP4Err Open3GP_( char *filename, int verbose, DecoderConfig *conf )
{

	/* for the 3gp File Format*/

	MP4Err err;
	int    OpenMovieFlags;
	int    TrackCount;
	int    isom_comp;
	int    rel4_comp;
	int    rel5_comp;
	int    i;
	u32    trackType;
	int    AWBFound = 0, AMRWPFound = 0;
	int    AWBtrack, AMRWPtrack;
	int    trackNumber;
	// open movie (3GP file)
	if( verbose ) {
		OpenMovieFlags = MP4OpenMovieDebug;
	}
	else {
		OpenMovieFlags = MP4OpenMovieNormal;
	}

	err = MP4OpenMovieFile( &moov, filename, OpenMovieFlags );
	if( err ) {
		return ( err );
	}

	err = GetBrand( moov, &isom_comp, &rel4_comp, &rel5_comp );

	// go through tracks of movie
	err = MP4GetMovieTrackCount( moov, &TrackCount );

	for( i = 1; i <= (int)TrackCount; i++ ) {
		err = FindWBPlusTrack( moov, i, &trackType );
		if( err ) {
			fprintf( stderr, "\n Unable de decode" );
			return ( err );
		}
		if( ( trackType & MP4NewTrackIsAWB ) ) {
			if( !AWBFound ) {
				AWBFound = 1;
				AWBtrack = i;
			}
			else
				printf( "More than one AWB track found. This track will be ignored!\n" );
		}
		if( ( trackType & MP4NewTrackIsAMRWP ) ) {
			if( !AMRWPFound ) {
				AMRWPFound = 1;
				AMRWPtrack = i;
			}
			else
				printf(
				    "More than one AWB-WB+ track found. This track will be ignored!\n" );
		}
	}

	if( AWBFound && AMRWPFound ) {
		printf( "\n AMR-WB and AMR-WB+ tracks found. Decoding only WB+ tracks" );
		AWBFound = 1;
	}

	if( AWBFound )
		trackNumber = AWBtrack;
	if( AMRWPFound )
		trackNumber = AMRWPtrack;

	err = MP4GetMovieIndTrack( moov, trackNumber, &trak );
	if( err ) {
		return ( err );
	}
	err = MP4GetTrackMedia( trak, &media );
	if( err ) {
		return ( err );
	}

	// err = MP4GetMediaHandlerDescription( media, &HandlerType, NULL );
	if( err ) {
		return ( err );
	}
	err = MP4CreateTrackReader( trak, &Reader );
	if( err ) {
		return ( err );
	}

	// err = reportAMRSpecificInfo(trak, WB);
	err = MP4NewHandle( 0, &SampleDataHandle );

	if( AMRWPFound ) {
		conf->extension = 1;
		isAMRWBFileFormat = 0;
	}
	else {
		conf->extension = 0;
		isAMRWBFileFormat = 1;
	}

	/* GetNextFrame3GP(&(conf->extension), &(conf->mode), &(conf->st_mode),
                  &(conf->fscale), NULL, 1); */
	return err;
}

/*
   Open a 3GP file for reading
*/
MP4Err Open3GP( short *tfi, FrameErasure *bfi, char *filename, int verbose, DecoderConfig *conf )
{

	/* for the 3gp File Format*/

	MP4Err err;
	int    OpenMovieFlags;
	int    TrackCount;
	int    isom_comp;
	int    rel4_comp;
	int    rel5_comp;
	int    i;
	u32    trackType;
	int    AWBFound = 0, AMRWPFound = 0;
	int    AWBtrack, AMRWPtrack;
	int    trackNumber;
	// open movie (3GP file)
	if( verbose ) {
		OpenMovieFlags = MP4OpenMovieDebug;
	}
	else {
		OpenMovieFlags = MP4OpenMovieNormal;
	}

	err = MP4OpenMovieFile( &moov, filename, OpenMovieFlags );
	if( err ) {
		return ( err );
	}

	err = GetBrand( moov, &isom_comp, &rel4_comp, &rel5_comp );

	// go through tracks of movie
	err = MP4GetMovieTrackCount( moov, &TrackCount );

	for( i = 1; i <= (int)TrackCount; i++ ) {
		err = FindWBPlusTrack( moov, i, &trackType );
		if( err ) {
			fprintf( stderr, "\n Unable de decode" );
			return ( err );
		}
		if( ( trackType & MP4NewTrackIsAWB ) ) {
			if( !AWBFound ) {
				AWBFound = 1;
				AWBtrack = i;
			}
			else
				printf( "More than one AWB track found. This track will be ignored!\n" );
		}
		if( ( trackType & MP4NewTrackIsAMRWP ) ) {
			if( !AMRWPFound ) {
				AMRWPFound = 1;
				AMRWPtrack = i;
			}
			else
				printf(
				    "More than one AWB-WB+ track found. This track will be ignored!\n" );
		}
	}

	if( AWBFound && AMRWPFound ) {
		printf( "\n AMR-WB and AMR-WB+ tracks found. Decoding only WB+ tracks" );
		AWBFound = 1;
	}

	if( AWBFound )
		trackNumber = AWBtrack;
	if( AMRWPFound )
		trackNumber = AMRWPtrack;
	if( !AWBFound && !AMRWPFound )
		return MP4NotFoundErr;

	err = MP4GetMovieIndTrack( moov, trackNumber, &trak );
	if( err ) {
		return ( err );
	}
	err = MP4GetTrackMedia( trak, &media );
	if( err ) {
		return ( err );
	}

	// err = MP4GetMediaHandlerDescription( media, &HandlerType, NULL );
	if( err ) {
		return ( err );
	}
	err = MP4CreateTrackReader( trak, &Reader );
	if( err ) {
		return ( err );
	}

	err = MP4NewHandle( 0, &SampleDataHandle );
	if( err ) {
		ISODisposeTrackReader( Reader );
		return err;
	}

	conf->extension = AMRWPFound;
	isAMRWBFileFormat = !AMRWPFound;
	return GetNextFrame3GP( tfi, bfi, &conf->extension, &conf->mode, &conf->st_mode, &conf->fscale, NULL, 1 );
}
