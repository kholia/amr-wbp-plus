import argparse
import json
import math
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile
import unittest
import wave


CODE_DIR = Path(__file__).resolve().parents[1] / "26304_ANSI-C_source_code_v6_6_0" / "c-code"
FIXED_CODE_DIR = CODE_DIR.parents[1] / "26273_ANSI-C_source_code_v6_5_0" / "c-code"
FIXTURES_DIR = Path(__file__).resolve().parent / "fixtures"
TICKET_6140_DIR = FIXTURES_DIR / "ffmpeg-ticket-6140"
TICKET_6140_FRAMES = {
    "mono_6": 2136747,
    "mono_15": 2135040,
    "mono_36": 2135040,
    "stereo_7": 2136747,
    "stereo_15": 2138112,
    "stereo_48": 2135040,
}
MODE_INDICES = (*range(9), *range(10, 14), *range(16, 48))
STEREO_MODES = {11, 13, *range(24, 48)}


def make_tone(path, channels, sample_rate):
    frames = bytearray()
    for sample in range(2 * sample_rate):
        for channel in range(channels):
            frequencies = (190 + channel * 140, 310 + channel * 230, 620 + channel * 90)
            value = sum(math.sin(math.tau * freq * sample / sample_rate) for freq in frequencies)
            frames.extend(struct.pack("<h", int(value * 2500)))
    with wave.open(str(path), "wb") as audio:
        audio.setparams((channels, 2, sample_rate, 0, "NONE", "not compressed"))
        audio.writeframes(frames)


class CodecTests(unittest.TestCase):
    bin_dir = CODE_DIR
    baseline_dir = None
    ffmpeg_amrwbplus = None
    library_backend = "float"

    @classmethod
    def setUpClass(cls):
        if not all((cls.bin_dir / name).is_file() for name in ("encoder-new", "decoder-new")):
            raise FileNotFoundError(f"Build encoder-new and decoder-new with make in {cls.bin_dir}")

        fixture_dir = tempfile.TemporaryDirectory()
        cls.addClassCleanup(fixture_dir.cleanup)
        cls.mono = Path(fixture_dir.name) / "mono.wav"
        cls.stereo = Path(fixture_dir.name) / "stereo.wav"
        cls.stereo_16k = Path(fixture_dir.name) / "stereo-16k.wav"
        cls.dtx = Path(fixture_dir.name) / "dtx.wav"
        make_tone(cls.mono, 1, 16000)
        make_tone(cls.stereo, 2, 48000)
        with wave.open(str(cls.stereo), "rb") as source:
            frames = source.readframes(source.getnframes())
        with wave.open(str(cls.stereo_16k), "wb") as audio:
            audio.setparams((2, 2, 16000, 0, "NONE", "not compressed"))
            audio.writeframes(b"".join(frames[i:i + 4] for i in range(0, len(frames), 12)))
        with wave.open(str(cls.mono), "rb") as source:
            params = source.getparams()
            tone = source.readframes(8000)
        with wave.open(str(cls.dtx), "wb") as audio:
            audio.setparams(params)
            audio.writeframes(tone + bytes(64000) + tone)

    def setUp(self):
        output = tempfile.TemporaryDirectory()
        self.addCleanup(output.cleanup)
        self.output = Path(output.name)

    def run_codec(self, program, *args, bin_dir=None, expected=0):
        command = (bin_dir or self.bin_dir) / f"{program}-new"
        result = subprocess.run([command, *args], capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, expected, result.stdout + result.stderr)
        return result

    def decode_library_reference(self, fmt, bitstream, pcm):
        if self.library_backend == "fixed":
            result = subprocess.run(
                [FIXED_CODE_DIR / "decoder-fx", "-ff", fmt, "-if", bitstream, "-of", pcm],
                capture_output=True, text=True, timeout=30,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.run_codec("decoder", "-ff", fmt, "-if", bitstream, "-of", pcm)

    def encode_decode(self, source, name, *options, raw=False, bin_dir=None):
        bitstream = self.output / (f"{name}.wbp" if raw else f"{name}.3gp")
        decoded = self.output / f"{name}.wav"
        format_args = ("-ff", "raw") if raw else ()
        self.run_codec("encoder", *options, *format_args, "-if", source, "-of", bitstream, bin_dir=bin_dir)
        self.run_codec("decoder", *format_args, "-if", bitstream, "-of", decoded, bin_dir=bin_dir)
        with wave.open(str(decoded), "rb") as audio:
            self.assertGreater(audio.getnframes(), 0)
            self.assertTrue(any(audio.readframes(audio.getnframes())))
        return bitstream, decoded

    def test_3gp_mode_matrix(self):
        cases = [(mode, False) for mode in MODE_INDICES] + [(mode, True) for mode in range(9)]
        for mode, backward_compatible in cases:
            with self.subTest(mode=mode, backward_compatible=backward_compatible):
                source = self.stereo if mode in STEREO_MODES else self.mono
                if mode in (11, 13):
                    source = self.stereo_16k
                options = ("-bc",) if backward_compatible else ()
                bitstream, decoded = self.encode_decode(source, "matrix", "-mi", str(mode), *options)
                bitstream.unlink()
                decoded.unlink()

    def test_raw_and_3gp_decoding_match(self):
        _, raw_audio = self.encode_decode(self.stereo, "raw", "-rate", "16", raw=True)
        _, container_audio = self.encode_decode(self.stereo, "container", "-rate", "16")
        self.assertEqual(raw_audio.read_bytes(), container_audio.read_bytes())

    def test_decodes_external_amr_wb_plus(self):
        bitstream = FIXTURES_DIR / "amr-wb+_encoded.3gp"
        decoded = self.output / "external.wav"
        self.run_codec("decoder", "-if", bitstream, "-of", decoded)
        with wave.open(str(decoded), "rb") as audio:
            self.assertEqual(audio.getnchannels(), 2)
            self.assertEqual(audio.getsampwidth(), 2)
            self.assertEqual(audio.getframerate(), 48000)
            self.assertEqual(audio.getnframes(), 115200)
            self.assertTrue(any(audio.readframes(115200)))

    def test_ffmpeg_amrwbplus_matches_native_decoder(self):
        if self.ffmpeg_amrwbplus is None:
            self.skipTest("Pass --ffmpeg-amrwbplus to exercise the external decoder")
        inputs = [(FIXTURES_DIR / "amr-wb+_encoded.3gp",)]
        inputs.extend(
            (TICKET_6140_DIR / f"3gp_{name}.3gp", TICKET_6140_DIR / f"raw_{name}.awb")
            for name in TICKET_6140_FRAMES
        )
        native = self.output / "native.wav"
        wrapped = self.output / "ffmpeg.wav"
        for bitstreams in inputs:
            self.decode_library_reference("3gp", bitstreams[0], native)
            for bitstream in bitstreams:
                with self.subTest(sample=bitstream.name):
                    result = subprocess.run(
                        [self.ffmpeg_amrwbplus, "-y", "-v", "error", "-i", bitstream,
                         "-c:a", "pcm_s16le", wrapped],
                        capture_output=True, text=True, timeout=30,
                    )
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assert_wav_matches(native, wrapped)

    def assert_wav_matches(self, expected_path, actual_path):
        with wave.open(str(expected_path), "rb") as expected, wave.open(str(actual_path), "rb") as actual:
            self.assertEqual(actual.getparams(), expected.getparams())
            self.assertEqual(actual.readframes(actual.getnframes()), expected.readframes(expected.getnframes()))

    def test_ffmpeg_raw_amrwbplus_from_pipe(self):
        if self.ffmpeg_amrwbplus is None:
            self.skipTest("Pass --ffmpeg-amrwbplus to exercise the raw demuxer")
        bitstream = TICKET_6140_DIR / "raw_mono_15.awb"
        # This bit rate uses 38 payload bytes and a 2-byte header in each of four frames.
        superframe = bitstream.read_bytes()[:160]
        decoded = self.output / "pipe.wav"
        command = [self.ffmpeg_amrwbplus, "-v", "error", "-xerror", "-f", "amrwbplus",
                   "-i", "pipe:0", "-c:a", "pcm_s16le"]
        result = subprocess.run([*command, decoded], input=superframe, capture_output=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr.decode())
        with wave.open(str(decoded), "rb") as audio:
            self.assertEqual(audio.getparams()[:4], (2, 2, 48000, 3840))
        invalid_superframes = {
            "truncated-payload": superframe[:-1],
            "truncated-header": superframe[:1],
            "reserved-frame-type": bytes([48]) + superframe[1:],
            "reserved-isf": superframe[:1] + bytes([14]) + superframe[2:],
            "incorrect-tfi": superframe[:41] + superframe[1:2] + superframe[42:],
            "changed-isf": superframe[:41] + bytes([0x47]) + superframe[42:],
        }
        for name, data in invalid_superframes.items():
            with self.subTest(case=name):
                result = subprocess.run(
                    [*command, self.output / f"{name}.wav"],
                    input=data, capture_output=True, timeout=30,
                )
                self.assertGreater(result.returncode, 0, result.stderr.decode())

    def test_ffmpeg_amr_wb_in_raw_amrwbplus_transport(self):
        if self.ffmpeg_amrwbplus is None:
            self.skipTest("Pass --ffmpeg-amrwbplus to exercise the raw demuxer")
        # The reference encoder cycles the transport frame index in AMR-WB mode.
        bitstream = self.output / "wb-transport.wbp"
        native = self.output / "wb-transport.wav"
        self.run_codec("encoder", "-mi", "1", "-ff", "raw", "-if", self.mono, "-of", bitstream)
        self.decode_library_reference("raw", bitstream, native)
        wrapped = self.output / "wb-transport-ffmpeg.wav"
        result = subprocess.run(
            [self.ffmpeg_amrwbplus, "-v", "error", "-xerror", "-f", "amrwbplus",
             "-i", bitstream, "-c:a", "pcm_s16le", wrapped],
            capture_output=True, text=True, timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assert_wav_matches(native, wrapped)

    def test_ffmpeg_ticket_6140_raw_and_3gp_match(self):
        container = self.output / "3gp.wav"
        raw = self.output / "raw.wav"
        for name, frames in TICKET_6140_FRAMES.items():
            with self.subTest(sample=name):
                bitstream_3gp = TICKET_6140_DIR / f"3gp_{name}.3gp"
                bitstream_raw = TICKET_6140_DIR / f"raw_{name}.awb"
                self.run_codec("decoder", "-if", bitstream_3gp, "-of", container)
                self.run_codec("decoder", "-ff", "raw", "-if", bitstream_raw, "-of", raw)
                with wave.open(str(container), "rb") as audio:
                    self.assertEqual(audio.getparams()[:4], (2, 2, 48000, frames))
                    pcm = audio.readframes(frames)
                    self.assertEqual(len(pcm), frames * 4)
                    self.assertTrue(any(pcm))
                self.assert_wav_matches(container, raw)

    def test_raw_matches_baseline(self):
        if self.baseline_dir is None:
            self.skipTest("Pass --baseline-dir to compare against an earlier build")
        bitstream, audio = self.encode_decode(self.stereo, "raw", "-rate", "16", raw=True)
        old_bitstream, old_audio = self.encode_decode(
            self.stereo, "baseline", "-rate", "16", raw=True, bin_dir=self.baseline_dir
        )
        self.assertEqual(bitstream.read_bytes(), old_bitstream.read_bytes())
        self.assertEqual(audio.read_bytes(), old_audio.read_bytes())

    def test_wb_dtx_in_both_containers(self):
        _, wb_audio = self.encode_decode(self.dtx, "wb-dtx", "-mi", "1", "-dtx", "-bc")
        _, wbplus_audio = self.encode_decode(self.dtx, "wbplus-dtx", "-mi", "1", "-dtx")
        self.assertEqual(wb_audio.read_bytes(), wbplus_audio.read_bytes())

    @unittest.skipUnless(shutil.which("ffprobe"), "ffprobe is required for 3GP metadata checks")
    def test_3gp_metadata(self):
        cases = [
            (self.stereo, ("-rate", "16"), "sawp", "1/72000", 24, 1.92),
            (self.mono, ("-mi", "1", "-bc"), "sawb", "1/16000", 100, 2.0),
            (self.mono, ("-mi", "10"), "sawp", "1/72000", 25, 2.0),
            (self.mono, ("-mi", "17", "-isf", "0.5"), "sawp", "1/72000", 12, 1.92),
        ]
        for index, (source, options, tag, time_base, frames, duration) in enumerate(cases):
            with self.subTest(options=options):
                bitstream, _ = self.encode_decode(source, f"metadata-{index}", *options)
                result = subprocess.run(
                    ["ffprobe", "-v", "error", "-show_entries",
                     "format=duration:stream=codec_tag_string,nb_frames,time_base",
                     "-of", "json", bitstream],
                    check=True, capture_output=True, text=True, timeout=30,
                )
                metadata = json.loads(result.stdout)
                self.assertEqual(metadata["streams"], [
                    {"codec_tag_string": tag, "time_base": time_base, "nb_frames": str(frames)}
                ])
                self.assertAlmostEqual(float(metadata["format"]["duration"]), duration)

    @unittest.skipUnless(shutil.which("ffmpeg"), "ffmpeg is required for the interoperability check")
    def test_ffmpeg_decodes_amr_wb(self):
        bitstream, _ = self.encode_decode(self.mono, "amr-wb", "-mi", "1", "-bc")
        subprocess.run(["ffmpeg", "-v", "error", "-i", bitstream, "-f", "null", "-"],
                       check=True, timeout=30)

    def test_missing_paths_report_errors(self):
        result = self.run_codec(
            "encoder", "-mi", "2", "-bc", "-if", self.mono,
            "-of", self.output / "missing-dir" / "output.3gp", expected=1,
        )
        self.assertIn("Error writing 3GP file", result.stderr)
        result = self.run_codec(
            "decoder", "-if", self.output / "missing.3gp", "-of", self.output / "out.wav", expected=1,
        )
        self.assertIn("Error opening 3GP file", result.stderr)


@unittest.skipUnless(all((FIXED_CODE_DIR / tool).is_file()
                         for tool in ("decoder-fx", "encoder-fx")),
                     "Build the native fixed-point encoder and decoder first")
class FixedPoint3GPTests(unittest.TestCase):
    def setUp(self):
        output = tempfile.TemporaryDirectory()
        self.addCleanup(output.cleanup)
        self.output = Path(output.name)

    def run_fixed(self, tool, *args):
        result = subprocess.run([FIXED_CODE_DIR / tool, *args], capture_output=True,
                                text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)

    def decode(self, source, fmt):
        path = self.output / f"decoded-{fmt}.wav"
        self.run_fixed("decoder-fx", "-ff", fmt, "-if", source, "-of", path)
        with wave.open(str(path), "rb") as audio:
            self.assertGreater(audio.getnframes(), 0)
        return path.read_bytes()

    def test_ticket_6140_container_matches_raw(self):
        for name in TICKET_6140_FRAMES:
            with self.subTest(name=name):
                self.assertEqual(
                    self.decode(TICKET_6140_DIR / f"3gp_{name}.3gp", "3gp"),
                    self.decode(TICKET_6140_DIR / f"raw_{name}.awb", "raw"),
                )

    def test_amr_wb_dtx_round_trip(self):
        tone = self.output / "tone.wav"
        make_tone(tone, 1, 16000)
        with wave.open(str(tone), "rb") as source:
            params = source.getparams()
            speech = source.readframes(8000)
        dtx = self.output / "dtx.wav"
        with wave.open(str(dtx), "wb") as audio:
            audio.setparams(params)
            audio.writeframes(speech + bytes(64000) + speech)

        raw = self.output / "speech.awb"
        container = self.output / "speech.3gp"
        options = ("-mi", "1", "-dtx", "-if", dtx)
        self.run_fixed("encoder-fx", *options, "-ff", "raw", "-of", raw)
        raw_pcm = self.decode(raw, "raw")
        for tag, compatible in (("sawp", ()), ("sawb", ("-bc",))):
            with self.subTest(tag=tag):
                self.run_fixed("encoder-fx", *options, *compatible,
                               "-ff", "3gp", "-of", container)
                self.assertEqual(self.decode(container, "3gp"), raw_pcm)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run the native AMR-WB+ regression suite.")
    parser.add_argument("--bin-dir", type=Path, default=CODE_DIR, help="directory containing the native binaries")
    parser.add_argument("--baseline-dir", type=Path, help="directory containing an earlier native build")
    parser.add_argument("--ffmpeg-amrwbplus", type=Path, help="FFmpeg executable built with libamrwbplus")
    parser.add_argument("--library-backend", choices=("float", "fixed"), default="float",
                        help="arithmetic backend linked into --ffmpeg-amrwbplus")
    args, unittest_args = parser.parse_known_args()
    CodecTests.bin_dir = args.bin_dir.resolve()
    CodecTests.library_backend = args.library_backend
    if args.baseline_dir:
        CodecTests.baseline_dir = args.baseline_dir.resolve()
    if args.ffmpeg_amrwbplus:
        CodecTests.ffmpeg_amrwbplus = args.ffmpeg_amrwbplus.resolve()
    unittest.main(argv=[__file__, *unittest_args])
