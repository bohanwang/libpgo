"""Fixed-step CLI, fit_micro equilibrium readings, and restart from frame two."""
from array import array
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile


def close(actual, expected, *, rtol=1e-5, atol=0.0):
    if not math.isclose(actual, expected, rel_tol=rtol, abs_tol=atol):
        raise AssertionError(f"{actual} differs from {expected}")


def state(frame):
    data = (frame / "state.u").read_bytes()
    rows, cols, size = struct.unpack_from("=iii", data)
    assert (rows, cols, size) == (4243 * 3, 1, 8)
    values = array("d")
    values.frombytes(data[12:])
    assert len(values) == rows
    return values


def main():
    executable, case = map(Path, sys.argv[1:3])
    exporter = Path(sys.argv[3]) if len(sys.argv) == 4 else None
    config = json.loads(case.read_text())
    converter = case.parents[2] / "convert_koiter.py"
    fields = json.loads(subprocess.check_output([sys.executable, converter, "1e6", ".35", ".06"]))
    for preset in case.parent.glob("*.json"):
        native = json.loads(preset.read_text())
        assert all(native[key] == value for key, value in fields.items())
    config["surface-mesh"] = str((case.parent / config["surface-mesh"]).resolve())
    # Independent accepted fit_micro readings at identical s (shell, bottom/top
    # penalty, bottom/top reaction). Both backends give zero IPC at every frame.
    reference = [
        (.340302312998, 7.09610063162e-6, 7.11116226429e-6, 135.326801700, 135.326801691),
        (1.34538816521, 2.74989554604e-5, 2.75621202244e-5, 265.958343478, 265.958343475),
        (2.99228831451, 5.99663539861e-5, 6.01149460243e-5, 392.094587536, 392.094587529),
    ]
    fields = ("shell", "bottom_energy", "top_energy", "bottom_reaction", "top_reaction")
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        path = work / "case.json"
        def run(output, *args, check=True, capture=False):
            config["output"] = str(output)
            path.write_text(json.dumps(config))
            return subprocess.run([executable, path, *args], check=check, capture_output=capture, text=True)

        for invalid in (0, -1, 1.5, True, "4", 2**63):
            config["threads"] = invalid
            rejected = run(work / "invalid", check=False, capture=True)
            assert rejected.returncode != 0 and "threads must be a positive integer" in rejected.stderr
        del config["threads"]

        full = work / "full"
        run(full)
        for step, expected in enumerate(reference, 1):
            frame = full / f"frame_{step:06d}"
            report = json.loads((frame / "step.json").read_text())["report"]
            assert report["step"] == step and report["s"] == step * .005
            assert report["held"] == [30, 31, 6562]
            assert report["status"] == "converged" and report["residual"] < config["solver-eps"]
            assert report["project-elastic-hessian"] is True
            before, after = report["before"], report["after"]
            assert before["ipc"] == after["ipc"] == 0
            state(frame)
            if step == 1:
                close(before["shell"], 0, atol=1e-20)
                for side in ("bottom", "top"):
                    assert before[f"{side}_vertices"] == 78
                    close(before[f"{side}_energy"], 4875, rtol=1e-12)
                    close(before[f"{side}_reaction"], 3900000, rtol=1e-12)
            for field, value in zip(fields, expected):
                close(after[field], value)

        if exporter:
            def export(samples):
                result = subprocess.run([exporter, path], check=True, capture_output=True, text=True)
                assert f"({samples} samples)" in result.stdout
                archive = Path(config["output"]) / "compression.abc"
                assert archive.read_bytes().startswith(b"Ogawa")
                return archive

            archive = export(4)
            previous = archive.read_bytes()
            # A failed re-export must preserve the last complete animation.
            config["scale"] *= 2
            path.write_text(json.dumps(config))
            assert subprocess.run([exporter, path]).returncode != 0
            assert archive.read_bytes() == previous
            config["scale"] /= 2

        source = full / "frame_000002"
        assert run(full, "--resume", source, check=False).returncode != 0
        # Resume the same physical case from the older plane-stress convention.
        metadata = source / "step.json"
        saved = json.loads(metadata.read_text())
        legacy = saved["case"]
        legacy.update(legacy.pop("compression"))
        legacy.update({"elastic-material": "compression-koiter-stvk", "shell-youngs-modulus": 1e6,
                       "shell-poisson-ratio": .35})
        del legacy["shell-bending-youngs-modulus"], legacy["shell-bending-poisson-ratio"]
        metadata.write_text(json.dumps(saved))
        fork = work / "fork"
        config["threads"] = 1
        replay = run(fork, "--resume", source, "--newton-log", capture=True)
        assert "tbb-max-parallelism=1" in replay.stdout.splitlines()
        assert [p.name for p in fork.glob("frame_*")] == ["frame_000003"]
        if exporter:
            export(1)
        final = json.loads((full / "compression.json").read_text())
        resumed = json.loads((fork / "compression.json").read_text())
        for field in fields + ("ipc",):
            close(resumed["after"][field], final["after"][field], rtol=1e-8, atol=1e-14)
        assert max(abs(a-b) for a, b in zip(state(full / "frame_000003"), state(fork / "frame_000003"))) < 1e-9

        # Step reports written before the common FEM option used the shell-specific key.
        metadata = source / "step.json"
        previous = json.loads(metadata.read_text())
        previous["report"]["project-shell-hessian"] = previous["report"].pop("project-elastic-hessian")
        metadata.write_text(json.dumps(previous))
        config["project-elastic-hessian"] = False
        unprojected = work / "unprojected"
        run(unprojected, "--resume", source)
        alternate = json.loads((unprojected / "compression.json").read_text())
        assert alternate["project-elastic-hessian"] is False
        assert alternate["residual"] < config["solver-eps"]
        for field, value in zip(fields, reference[-1]):
            close(alternate["after"][field], value)
        del config["project-elastic-hessian"]

        # A clipped final step in a fresh fork, and the original one-step API.
        config["compression"]["s"] = .0125
        clipped = work / "clipped"
        run(clipped, "--resume", source)
        assert json.loads((clipped / "compression.json").read_text())["s"] == .0125
        del config["compression"]["delta-s"]
        config["compression"]["s"] = .001
        single = work / "single"
        run(single)
        assert [p.name for p in single.glob("frame_*")] == ["frame_000001"]


if __name__ == "__main__":
    main()
