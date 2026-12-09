#### Basic Information

The floating-point codec was checked against 3GPP TS 26.304 V19.0.0
(Release 19, October 2025). The `26304-j00.zip` release contains
`26304-i00_ANSI-C_source_code.zip`, which is byte-for-byte identical to the
codec source bundle in `26304-f00.zip` and `26304-g00.zip`.

The TS 26.412 V19.0.0 release (`26412-j00.zip`) ships a Win32 ISO media
DLL and its public headers. The native build uses the bundled ISO base media
source in `c-code/libbase` to read and write 3GP files.

The bundled Windows executables and their `er-libisomedia.dll` match the
Windows files inside `26304-j00.zip` byte-for-byte. The encoder imports
`MP4NewMovieWithoutIODS` from that DLL. The separate `libisomedia.dll` in
`26412-j00.zip` lacks this export.

Floating-point implementation -> http://www.3gpp.org/ftp/Specs/archive/26_series/26.304/

Fixed-point implementation -> http://www.3gpp.org/ftp/Specs/archive/26_series/26.273/

3GPP file format -> http://www.3gpp.org/ftp/Specs/archive/26_series/26.412

Test suite -> https://www.3gpp.org/ftp/Specs/archive/26_series/26.274

I would love to port this to FFmpeg (assuming no licensing issues...) - looking
for FFmpeg mentors!

#### Usage

Build and run the native encoder and decoder with GCC and Make.

```sh
cd 26304_ANSI-C_source_code_v6_6_0/c-code
make
./encoder-new -rate 16 -if input.wav -of out.3gp
./decoder-new -if out.3gp -of out.wav
```

The bundled Windows executables can also be run under Wine.

```
$ wget http://www.music.helsinki.fi/tmt/opetus/uusmedia/esim/a2002011001-e02-16kHz.wav

$ wine encoder.exe -rate 16 -if a2002011001-e02-16kHz.wav -of out.3gp
3gp File Format
Encoding @  16.00kbps
 --- Running ---

$ mediainfo out.3gp
General
Complete name                            : out.3gp
Format                                   : MPEG-4
Format profile                           : 3GPP Media Release 6 Basic
Codec ID                                 : 3gp6 (3gp6/isom)
File size                                : 110 KiB
Duration                                 : 54 s 160 ms
Overall bit rate mode                    : Constant
Overall bit rate                         : 16.7 kb/s
Encoded date                             : UTC 2017-02-10 06:10:58
Tagged date                              : UTC 2017-02-10 06:10:58

Audio
ID                                       : 1
Format                                   : sawp
Codec ID                                 : sawp
Duration                                 : 54 s 160 ms
Bit rate mode                            : Constant
Bit rate                                 : 16.2 kb/s
Channel(s)                               : 2 channels
Sampling rate                            : 6 464 Hz
Bit depth                                : 16 bits
Stream size                              : 107 KiB (97%)
Encoded date                             : UTC 2017-02-10 06:10:58
Tagged date                              : UTC 2017-02-10 06:10:58

$ wine decoder.exe -if out.3gp -of out.wav
...
File type brand '3gp6' minor version 256
Compatible brands: 'isom' (yes) '3gp4' (no) '3gp5' (no)
Track 1 'sawp'  Duration 54.160s  Time scale 72000
Decoding @  16.00kbps

$ mediainfo out.wav
General
Complete name                            : out.wav
Format                                   : Wave
File size                                : 9.92 MiB
Duration                                 : 54 s 160 ms
Overall bit rate mode                    : Constant
Overall bit rate                         : 1 536 kb/s

Audio
Format                                   : PCM
Format settings, Endianness              : Little
Format settings, Sign                    : Signed
Codec ID                                 : 1
Duration                                 : 54 s 160 ms
Bit rate mode                            : Constant
Bit rate                                 : 1 536 kb/s
Channel(s)                               : 2 channels
Sampling rate                            : 48.0 kHz
Bit depth                                : 16 bits
Stream size                              : 9.92 MiB (100%)
```

#### FFmpeg AMR-WB+ decoder

The local FFmpeg wrapper decodes AMR-WB+ audio in 3GP files with the `sawp`
sample entry. It uses FFmpeg's MOV demuxer and requires `libamrwbplus` 1.2
or later. Version 1.2 includes the stereo autocorrelation bounds fix and
the legacy AMR-WB signed shift fixes.
Build the library here, then configure the companion FFmpeg checkout.

```sh
amr_src="$PWD/26304_ANSI-C_source_code_v6_6_0/c-code"
ffmpeg_src="$HOME/repos/ffmpeg"
make -C "$amr_src" library
mkdir -p "$ffmpeg_src/build-amrwbplus"
cd "$ffmpeg_src/build-amrwbplus"
PKG_CONFIG_PATH="$amr_src${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}" \
  ../configure --enable-nonfree --enable-libamrwbplus
make -j4
./ffmpeg -i /path/to/input.3gp -c:a pcm_s16le decoded.wav
./ffmpeg -f amrwbplus -i /path/to/input.awb -c:a pcm_s16le decoded.wav
```

Select the library's arithmetic backend at build time. The default is
floating-point (TS 26.304). The fixed-point backend uses TS 26.273.

```sh
make -C "$amr_src" library AMRWBPLUS_BACKEND=fixed
make -C "$ffmpeg_src/build-amrwbplus" -W libavcodec/libamrwbplus.o ffmpeg
```

Use `AMRWBPLUS_BACKEND=float` to switch back. Both builds publish
`libamrwbplus.a` and use the same header and pkg-config module. Make keeps
their objects separate, so switching works without a clean build. Relink
applications after switching because the library is static. The standalone
reference encoders and decoders use their own build targets.

FFmpeg detects raw AMR-WB+ when it sees a sequence of valid transport
frames. Use `-f amrwbplus` to select the demuxer explicitly, including for
short clips that do not contain enough frames to identify automatically.

#### Native fixed-point encoder and decoder

Build the TS 26.273 fixed-point reference code with a C17 compiler and GNU
Make. The encoder and decoder default to raw AMR-WB and AMR-WB+ streams.
Use `-ff 3gp` for 3GP files. The fixed-point and floating-point builds share
the repository's native 3GP adapter. Use `-bc` with an AMR-WB mode to write
an AMR-WB-compatible `sawb` track.

```sh
make -C 26273_ANSI-C_source_code_v6_5_0/c-code
26273_ANSI-C_source_code_v6_5_0/c-code/decoder-fx -ff raw -if input.awb -of decoded.wav
26273_ANSI-C_source_code_v6_5_0/c-code/decoder-fx -ff 3gp -if input.3gp -of decoded.wav
26273_ANSI-C_source_code_v6_5_0/c-code/encoder-fx -ff 3gp -mi 23 -if input.wav -of encoded.3gp
```

#### Tests

After building the native binaries, run the regression suite from the repository root.

```sh
python3 tests/test_codec.py
```

With the fixed-point tools built, run just their container tests with
`python3 tests/test_codec.py FixedPoint3GPTests`.
For a fixed-point FFmpeg build, pass `--library-backend fixed` alongside
`--ffmpeg-amrwbplus /path/to/ffmpeg` to compare PCM with the fixed-point CLI.

The suite generates its PCM inputs and covers 54 AMR-WB and AMR-WB+ 3GP
combinations, DTX, raw decoding, and file errors. It also decodes the
[external AMR-WB+ fixtures](tests/fixtures/README.md) and checks that each
raw and 3GP pair from FFmpeg ticket 6140 produces identical PCM. It uses
`ffprobe` for container metadata checks and `ffmpeg` for an AMR-WB
interoperability check when those tools are installed. Pass `--bin-dir`
to test binaries in a different directory or `--baseline-dir` to compare raw output byte-for-byte
with an earlier build. Pass `--ffmpeg-amrwbplus /path/to/ffmpeg` to compare
the external wrapper's decoded PCM with the native decoder on the raw and 3GP fixtures.

See [3GPP TS 26.274 decoder tests](tests/TS26274.md) to run the official AMR-WB
vectors and AMR-WB+ objective comparisons from a local `26274-j00.zip`.

See [Windows and native decoder arithmetic](#windows-and-native-decoder-arithmetic)
for the PCM comparison on the FFmpeg fixture.

#### Windows and native decoder arithmetic

**Keep the native compiler default floating-point arithmetic.** On x86-64,
GCC defaults to SSE. Use x87 when investigating differences with the bundled
32-bit Windows decoder. For exact legacy output, use the archived executable
and its matching DLL as the reference. The closest x87 rebuild still produced
some different samples. [GCC x86 floating-point options](https://gcc.gnu.org/onlinedocs/gcc/x86-Options.html)

Both decoders produced 115,200 frames of 48 kHz, 16-bit stereo PCM from
[`amr-wb+_encoded.3gp`](tests/fixtures/README.md), a 2.4-second clip. The
default native build differed from the bundled decoder by 16.90 PCM counts RMS,
about 0.35% of the reference signal's RMS level. The peak difference was 208
counts, or 0.63% of full scale. Of 230,400 interleaved samples, 155,938 differed.
Each WAV had identical left and right channels. The first difference was at
zero-based frame 8,161, about 170 ms into the clip.

The pre-update and current native decoders produced byte-identical WAVs.
I also unpacked the 30 AMR-WB+ superframes into the raw format and decoded
them with both programs. The native raw and 3GP WAVs matched byte-for-byte.
The bundled decoder produced a shorter WAV on the raw path, and its PCM
matched the corresponding prefix of its 3GP output exactly. The difference
between builds persisted when bypassing the 3GP readers.

##### Controlled compiler tests

Disassembly showed x87 arithmetic in the Windows executable and scalar
SSE arithmetic in the GCC 16.2.1 x86-64 build. I held the fixture and native
3GP reader fixed, then rebuilt selected codec files using
`-O2 -mfpmath=387 -fexcess-precision=standard` with the x87 significand
precision set to 53 bits for the experiment.

| Native arithmetic configuration | RMS difference vs. Windows | Peak difference |
| --- | ---: | ---: |
| Default GCC SSE | 16.901 counts | 208 counts |
| x87 only for `E_LPC_f_isp_a_conversion` | 7.845 counts | 114 counts |
| x87 for LPC conversion, interpolation, and spectral-frequency decoding | 0.755 counts | 16 counts |
| x87 across the codec, with the native 3GP reader | 0.755 counts | 16 counts |

The main contributor was `E_LPC_f_isp_a_conversion`, which expands two
polynomials and combines their coefficients to form the linear prediction
filter. The reconstruction combines those coefficients with previous output
samples, so rounding changes can propagate through the filter. Changing
arithmetic in the three coefficient-related files reduced the RMS gap by about
96% on this fixture. The source files are
[`lib_amr/enc_lpc.c`](26304_ANSI-C_source_code_v6_6_0/c-code/lib_amr/enc_lpc.c),
[`common/int_lpc.c`](26304_ANSI-C_source_code_v6_6_0/c-code/common/int_lpc.c), and
[`common/qpisf_2s.c`](26304_ANSI-C_source_code_v6_6_0/c-code/common/qpisf_2s.c).

The remaining residual is unresolved. GCC's x87 excess-precision and rounding
settings also changed the result, so choosing x87 alone gives no bit-exact
guarantee. These measurements cover one fixture. A portability or conformance
decision should use the relevant reference vectors and their acceptance
criteria, with the compiler and arithmetic settings recorded.
[GCC excess-precision options](https://gcc.gnu.org/onlinedocs/gcc/Optimize-Options.html#index-fexcess-precision)

##### Checking the exact legacy PCM hash

The optional `native-legacy` target builds 32-bit Linux binaries alongside
the default native build. It requires an x86 GCC toolchain with 32-bit C
library headers and libraries.

```sh
cd 26304_ANSI-C_source_code_v6_6_0/c-code
make native-legacy
./decoder-native-legacy -if ../../tests/fixtures/amr-wb+_encoded.3gp -of legacy.wav
```

The target produces `encoder-native-legacy` and `decoder-native-legacy`.
GCC's `-mpc64` sets the x87 significand precision to 53 bits at startup.

A native 32-bit Linux build matched the Windows executable more closely.
The codec was compiled with GCC 16.2.1 using
`-m32 -march=i686 -mno-sse -mno-sse2 -mfpmath=387 -O2 -fexcess-precision=fast`
and the x87 significand precision was set to 53 bits at startup. Its PCM
differed in 652 of 230,400 samples. Every difference was one count, and the
RMS difference was 0.0532 counts. The optimization and precision settings
tested on both 32-bit and 64-bit Linux gave no exact PCM match. The closest
result used `-O1` and 64-bit x87 significand precision and still differed
by one count in 640 samples.

| Decoder | SHA-256 of the WAV `data` chunk |
| --- | --- |
| Bundled Windows executable | `3942fe3cf059e57a0e40eb2e0343de135766fb8d71d2b1a54875244521276b08` |
| 32-bit native x87, `-O2`, 53-bit significand | `0247161efc8e3c2d7116553fdba58124f0ca1902a233682dab4836eae62868c5` |

The Windows startup code selects 53-bit x87 precision. Its LPC routine also
retains one scale factor in an x87 register while storing the other as a
32-bit float. The two compilers can make different register and rounding
choices even with the same arithmetic unit and precision setting.

I captured the floats immediately before PCM conversion in temporary copies
of both decoders. The floats already differed, and applying the same rounding
rule to those floats reproduced each decoder's PCM exactly. At the first
different PCM frame, frame 11,070, the Windows float was 5215.49951171875
and the native float was 5215.5009765625. They rounded to 5215 and 5216.
Use the Windows PCM hash as the exact legacy oracle for this fixture and a
separate expected hash for a pinned native build.

##### Links

- https://github.com/MPEGGroup/isobmff/
