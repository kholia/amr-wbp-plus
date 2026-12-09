"""Run the TS 26.274 decoder vectors from a local 26274-j00.zip."""

import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor
from fnmatch import fnmatchcase
import io
import json
import math
from pathlib import Path
import re
import shlex
import shutil
import statistics
import subprocess
import sys
import tempfile
import wave
import zipfile


ROOT = Path(__file__).resolve().parents[1]
CODEC = ROOT / "26304_ANSI-C_source_code_v6_6_0/c-code"
AMR_WB = "bitexact/amr-wb/"
EXTENSION = "bitexact/decoder_testv/"
PEAQ = "objective/peaq/"
WB_RATES = (660, 885, 1265, 1425, 1585, 1825, 1985, 2305, 2385)


def stage(archive, name, directory):
    target = directory / Path(name).name
    target.write_bytes(archive.read(name))
    return target


def run(command, directory, timeout):
    result = subprocess.run(command, cwd=directory, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, errors="replace",
                            timeout=timeout)
    if result.returncode:
        raise RuntimeError(f"{shlex.join(map(str, command))} exited {result.returncode}\n"
                           f"{result.stdout[-2000:]}")
    return result.stdout


def read_pcm(path, rate, empty_input):
    with wave.open(str(path), "rb") as wav:
        frames = wav.getnframes()
        pcm = wav.readframes(frames)
        channels = wav.getnchannels()
        empty_output = frames == 0
        if (wav.getframerate() != rate or wav.getsampwidth() != 2 or
                channels not in (1, 2) or empty_output != empty_input or
                len(pcm) != 2 * channels * frames):
            raise ValueError(f"Unexpected PCM format or length in {path.name}")
        return (channels, frames), pcm


def pcm_difference(reference, candidate):
    # WAV samples are little-endian. For signed 16-bit subtraction, the
    # host must interpret the sample bytes in the same order.
    ref, out = array("h", reference), array("h", candidate)
    if sys.byteorder != "little":
        ref.byteswap()
        out.byteswap()
    first = None
    count = peak = squared = 0
    for index, (expected, actual) in enumerate(zip(ref, out)):
        delta = abs(expected - actual)
        if delta:
            if first is None:
                first = index
            count += 1
            peak = max(peak, delta)
            squared += delta * delta
    return dict(first_different_sample=first, different_samples=count,
                peak_pcm_error=peak, rms_pcm_error=math.sqrt(squared / len(ref)))


def amr_wb_cases():
    for mode, rate in enumerate(WB_RATES):
        for index in range(24):
            yield f"1.{mode}/T{index:02}", AMR_WB + f"T/T_{rate}/T{index:02}_{rate}.cod", ()
        for index in range(1, 6):
            name = f"DTX_test_vectors/T_{rate}/Dtx{index}_{rate}.cod"
            yield f"2.{mode}/Dtx{index}", AMR_WB + "T/" + name, ()
    yield "mode-switch/T22", AMR_WB + "T/T_mode/T22.cod", ()


def extension_cases(archive):
    # Translate the reference batch file's literal invocations and option variables.
    script = archive.read(EXTENSION + "testv_dec.bat").decode("ascii")
    options = {}
    for line in script.splitlines():
        match = re.fullmatch(r"SET ((?:CLEAN|FER)_OPTIONS\d+k)=(.*)", line)
        if match:
            options[match[1]] = match[2]
        if line.startswith(r"%EXE_DIR%\%REFERENCE_EXE% "):
            line = line.split(" ", 1)[1]
            for key, value in options.items():
                line = line.replace(f"%{key}%", value)
            before, files = line.split(" -if ", 1)
            source, output = files.split(" -of ", 1)
            destination, *after = output.split()
            group, name = destination.split("\\")
            group = {"%OUT_DIR_CLEAN%": "clean", "%OUT_DIR_FER%": "fer"}[group]
            source = source.replace("%BIT_DIR%\\", "bit/")
            yield f"{group}/{name}", EXTENSION + source, tuple(before.split() + after)


def objective_cases(archive):
    for major in range(3, 9):
        script = archive.read(PEAQ + f"decoder_tests/test{major}.csh").decode("ascii")
        options = shlex.split(re.search(r"^set enc_opts=\((.*)\)$", script, re.M)[1])
        items = re.search(r"^set filelist = '([^']+)'", script, re.M)[1].split(",")
        if len(options) != (5 if major in (3, 4) else 3) or len(items) != len(set(items)):
            raise ValueError(f"Unexpected objective test matrix in test{major}.csh")
        decoder_options = ["-ff", "raw", "-fs", "48000"]
        if major in (7, 8):
            decoder_options += ["-mono"]
        if major in (4, 6, 8):
            decoder_options += ["-fer", "ferpat_FER.1_SEED12345.dat"]
        for minor, config in enumerate(options):
            for item in items:
                yield (f"{major}.{minor}/{item}", PEAQ + f"audiodir/{item}.wav",
                       tuple(decoder_options), tuple(shlex.split(config)))


def evaluate(args, archive, suite, reference, case, directory):
    name, source, options, *encoder_options = case
    row = {"case": name}
    try:
        stream = stage(archive, source, directory)
        options = list(options) or ["-ff", "raw", "-fs", "16000"]
        if "-fer" in options:
            pattern = options[options.index("-fer") + 1]
            folder = PEAQ + "decoder_tests/" if suite == "objective" else EXTENSION
            stage(archive, folder + pattern, directory)
        if encoder_options:
            run([args.encoder, *encoder_options[0], "-ff", "raw",
                 "-if", stream.name, "-of", "input.wbp"], directory, args.timeout)
            stream = directory / "input.wbp"
            if not stream.stat().st_size:
                raise ValueError("Encoder produced an empty bitstream")
        options += ["-if", stream.name, "-of"]
        run([args.wine, reference, *options, "reference.wav"], directory, args.timeout)
        run([args.decoder, *options, "candidate.wav"], directory, args.timeout)
        rate = int(options[options.index("-fs") + 1])
        empty_input = stream.stat().st_size == 0
        ref_shape, ref_pcm = read_pcm(directory / "reference.wav", rate, empty_input)
        pcm_shape, pcm = read_pcm(directory / "candidate.wav", rate, empty_input)
        row.update(rate=rate, reference_shape=ref_shape, candidate_shape=pcm_shape,
                   pcm_equal=(ref_shape == pcm_shape and ref_pcm == pcm))
        if suite == "amr-wb":
            if ref_shape[0] != 1 or pcm_shape[0] != 1:
                raise ValueError("AMR-WB output must be mono")
            if ref_shape == pcm_shape and not row["pcm_equal"]:
                row.update(pcm_difference(ref_pcm, pcm))
        if suite == "objective":
            # The suite uses the CLI's default stereo output even for the
            # mono coding tests. Only the downmix tests request mono PCM.
            channels = 1 if "-mono" in options else 2
            if ref_shape[0] != channels or pcm_shape[0] != channels:
                raise ValueError(f"Expected {channels} output channel(s)")
            output = run([args.peaq, "reference.wav", "candidate.wav"], directory, args.timeout)
            match = re.search(r"^\s*Objective Difference Grade:\s*(\S+)", output, re.M)
            if not match or not math.isfinite(float(match[1])):
                raise ValueError(f"Missing or invalid PEAQ score: {output[-1000:]}")
            row["odg"] = float(match[1])
    except (OSError, RuntimeError, ValueError, EOFError, wave.Error,
            subprocess.TimeoutExpired) as error:
        row["error"] = str(error)
    return row


def summarize(suite, rows, partial):
    errors = [row for row in rows if "error" in row]
    if errors:
        for row in errors[:5]:
            print(f"  {row['case']}: {row['error']}")
    equal = sum(row.get("pcm_equal", False) for row in rows)
    different_shape = sum(row["reference_shape"] != row["candidate_shape"]
                          for row in rows if "candidate_shape" in row)
    print(f"{suite}: {len(rows)} cases, {equal} PCM matches, "
          f"{different_shape} length/channel differences, {len(errors)} errors", flush=True)
    failed = bool(errors)
    if suite == "amr-wb":
        for group in ("1.", "2.", "mode-switch"):
            cases = [row for row in rows if row["case"].startswith(group)]
            if not cases:
                continue
            exact = sum(row.get("pcm_equal", False) for row in cases)
            print(f"  {group} {exact}/{len(cases)} exact")
    if suite in ("amr-wb", "extension"):
        failed |= equal != len(rows)
    if suite == "objective":
        groups = {}
        for row in rows:
            groups.setdefault(row["case"].split("/")[0], []).append(row)
        for group, cases in groups.items():
            scores = [row["odg"] for row in cases if "odg" in row]
            if len(scores) != len(cases):
                print(f"  {group}: incomplete ({len(scores)}/{len(cases)} scores)")
                continue
            mean, worst = statistics.mean(scores), min(scores)
            mean_limit = -0.075 if group.startswith("6.") else -0.05
            passed = worst >= -0.2 and mean >= mean_limit
            failed |= not passed
            status = "partial" if partial else "PASS" if passed else "FAIL"
            print(f"  {group}: {status} ({len(scores)} items, "
                  f"worst {worst:.4f}, mean {mean:.4f})")
    return failed


def run_suite(args, package, suite, work):
    member = "objective" if suite == "objective" else "bitexact"
    with zipfile.ZipFile(io.BytesIO(package.read(f"{member}_26274_v17_0_0.zip"))) as archive:
        if suite == "objective":
            folder, binary, cases = PEAQ + "bin/", "decoder_fx.exe", list(objective_cases(archive))
        elif suite == "extension":
            folder, binary, cases = EXTENSION + "bin/", "decoder_fxd.exe", list(extension_cases(archive))
        else:
            folder, binary, cases = AMR_WB + "exes/", "decoder_fx.exe", list(amr_wb_cases())
        expected = {"amr-wb": 262, "extension": 28, "objective": 1281}
        if len(cases) != expected[suite] or len({case[0] for case in cases}) != len(cases):
            raise ValueError(f"Unexpected number of {suite} cases: {len(cases)}")
        if args.case:
            cases = [case for case in cases if fnmatchcase(case[0], args.case)]
            if not cases:
                raise ValueError(f"No {suite} case matches {args.case!r}")
        for case in cases:
            archive.getinfo(case[1])
        refdir = work / suite
        refdir.mkdir()
        reference = stage(archive, folder + binary, refdir)
        stage(archive, folder + "er-libisomedia.dll", refdir)

        def check(case):
            with tempfile.TemporaryDirectory(dir=refdir) as path:
                return evaluate(args, archive, suite, reference, case, Path(path))

        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            rows = []
            for index, row in enumerate(pool.map(check, cases), 1):
                rows.append(row)
                if index % 100 == 0:
                    print(f"  {index}/{len(cases)} cases completed", flush=True)
            return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--suite", choices=("all", "amr-wb", "extension", "objective"),
                        default="all", help="decoder tests to run (default: all)")
    parser.add_argument("--decoder", type=Path, default=CODEC / "decoder-new")
    parser.add_argument("--encoder", type=Path, default=CODEC / "encoder-new")
    parser.add_argument("--wine", default="wine")
    parser.add_argument("--peaq", default="PQevalAudio", help="path to McGill's PQevalAudio")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--timeout", type=int, default=360, help="limit per command in seconds")
    parser.add_argument("--case", help="only run cases matching this glob within one suite")
    parser.add_argument("--work-dir", type=Path, help="parent for temporary test files")
    parser.add_argument("--report", type=Path, help="write detailed JSON results")
    args = parser.parse_args()
    suites = ("amr-wb", "extension", "objective") if args.suite == "all" else (args.suite,)
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.timeout < 1:
        parser.error("--timeout must be positive")
    if args.case and args.suite == "all":
        parser.error("--case requires a single suite")
    tools = ["decoder", "wine"]
    if "objective" in suites:
        tools += ["encoder", "peaq"]
    for name in tools:
        binary = shutil.which(str(getattr(args, name)))
        if binary is None:
            parser.error(f"{name} executable unavailable: {getattr(args, name)}")
        setattr(args, name, Path(binary).resolve())
    report = {}
    failed = False
    try:
        with zipfile.ZipFile(args.archive) as package, tempfile.TemporaryDirectory(
                prefix="ts26274-", dir=args.work_dir) as directory:
            for suite in suites:
                print(f"Running {suite} decoder tests...", flush=True)
                rows = run_suite(args, package, suite, Path(directory).resolve())
                report[suite] = rows
                failed |= summarize(suite, rows, args.case is not None)
        if args.report:
            args.report.write_text(json.dumps(report, indent=2) + "\n")
    except (OSError, KeyError, ValueError, zipfile.BadZipFile) as error:
        parser.exit(2, f"TS 26.274 suite: {error}\n")
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
