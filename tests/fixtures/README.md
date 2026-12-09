# Codec fixtures

[`amr-wb+_encoded.3gp`](amr-wb+_encoded.3gp) is a 2.4-second stereo
AMR-WB+ (`sawp`) sample with 30 packets. Igor Gueths uploaded it in
December 2008 while testing AMR-WB+ support in FFmpeg.
[FFmpeg mailing list post](https://ffmpeg.org/pipermail/ffmpeg-devel/2008-December/044316.html)

The local file matches the archive's published MD5 checksum
`ee2dd40e7fdc4bad1a13166c29f73952`. Its SHA-256 is
`033ba5fadf9014c839c51db3baae7d16d2eeca11338e3f6ef03efb618e037e02`.
[Original file](https://samples.ffmpeg.org/A-codecs/amr/amr-wb+_encoded/)

The archive listing and uploader's post give no redistribution license.

## FFmpeg ticket 6140

[`ffmpeg-ticket-6140/`](ffmpeg-ticket-6140/) contains the twelve AMR-WB+
files from Marcel Langner's `samples.zip` attachment. The six encodings
cover mono at nominal rates of 6, 15, and 36 kb/s and stereo at 7, 15,
and 48 kb/s. Each encoding has a 3GP file and a matching raw `.awb` file.
The archive also includes `original.mp3`, which is outside the codec tests.
[Original archive](https://trac.ffmpeg.org/raw-attachment/ticket/6140/samples.zip)
[Uploader's post](https://ffmpeg.org/pipermail/ffmpeg-devel/2023-November/316529.html)

The downloaded ZIP has SHA-256
`ce1dd80e72fcb5130b402e68690ad059173191329cd74d35264ff71019a01beb`.
The regression compares decoded PCM for each raw and 3GP pair using the
native decoder. Both mono and stereo inputs produce stereo 48 kHz output
with the native decoder's default settings. The optional FFmpeg test
auto-detects and decodes all twelve files, then compares the PCM against
the native decoder.
