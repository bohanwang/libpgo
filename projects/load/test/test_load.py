"""Exercise static IPC face loading on a closed triangular prism with three top vertices."""
import json
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile


def main(executable, example, exporter=None):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "prism.obj").write_text(
            "v 0 0 0\nv 1 0 0\nv 0 0 1\nv 0 1 0\nv 1 1 0\nv 0 1 1\n"
            "f 1 2 3\nf 4 6 5\nf 1 4 5\nf 1 5 2\nf 2 5 6\nf 2 6 3\nf 3 6 4\nf 3 4 1\n"
        )
        config = json.loads(Path(example).read_text())
        projects = Path(example).resolve().parents[2]
        compression = json.loads((projects / "compression/config/neovius_5x5x3.json").read_text())
        for key in compression:
            if key in ("elastic-material", "contact-model") or key.startswith(("shell-", "ipc-")):
                assert config[key] == compression[key], key
        config.update({"surface-mesh": "prism.obj", "shell-youngs-modulus": 1e5,
                       "shell-bending-youngs-modulus": 4e5, "threads": 1, "solver-eps": 1e-6})
        config["load"]["total-force"] = 9
        path = root / "test.json"

        def solve(steps):
            output = root / f"steps-{steps}"
            config["load"]["load-steps"] = steps
            config["output"] = str(output)
            path = root / "test.json"
            path.write_text(json.dumps(config))
            subprocess.run([executable, path], check=True)
            report = json.loads((output / "load.json").read_text())
            assert report["top_vertices"] == report["bottom_vertices"] == 3
            assert report["force_per_top_vertex"] == -3 and report["applied_force"] == -9
            assert report["free_residual_inf"] < config["solver-eps"]
            assert abs(report["bottom_reaction"] - 9) < 3 * config["solver-eps"]
            assert report["mean_top_displacement"] < 0
            state = (output / "deform0000.u").read_bytes()
            assert struct.unpack_from("=iii", state) == (18, 3, 8)
            u = struct.unpack_from("=18d", state, 12)
            assert all(v == 0 for v in u[:9])
            assert abs(sum(u[i] for i in (10, 13, 16)) / 3 - report["mean_top_displacement"]) < 1e-12
            return u
        single, ramped = solve(1), solve(3)
        assert max(abs(x-y) for x, y in zip(single, ramped)) < 1e-9
        full = root / "steps-3"
        reference = json.loads((full / "load.json").read_text())
        for step in range(1, 4):
            frame = full / f"frame_{step:06}"
            accepted = json.loads((frame / "step.json").read_text())["report"]
            assert accepted["step"] == step and accepted["applied_force"] == -3 * step
            assert accepted["status"] == "converged" and accepted["free_residual_inf"] < config["solver-eps"]
            assert struct.unpack_from("=iii", (frame / "state.u").read_bytes()) == (18, 1, 8)

        def export(samples):
            result = subprocess.run([exporter, path], check=True, text=True, capture_output=True)
            assert f"({samples} samples)" in result.stdout
            assert (Path(config["output"]) / "load.abc").read_bytes().startswith(b"Ogawa")

        # Recreate the disk state after an interruption following accepted step 2.
        partial = root / "interrupted"
        partial.mkdir()
        for step in (1, 2):
            name = f"frame_{step:06}"
            shutil.copytree(full / name, partial / name)
        (partial / ".pending-interrupted").mkdir()
        config["output"] = str(partial)
        path.write_text(json.dumps(config))
        source = partial / "frame_000002"
        before = (source / "state.u").read_bytes()
        assert subprocess.run([executable, path]).returncode != 0
        assert subprocess.run([executable, path, "--resume", partial / "frame_000001"]).returncode != 0
        if exporter:
            export(3)
        subprocess.run([executable, path, "--resume", source], check=True)
        assert (source / "state.u").read_bytes() == before
        resumed = struct.unpack_from("=18d", (partial / "deform0000.u").read_bytes(), 12)
        assert max(abs(a-b) for a, b in zip(resumed, ramped)) < 1e-12
        report = json.loads((partial / "load.json").read_text())
        assert abs(report["bottom_reaction"] - reference["bottom_reaction"]) < 1e-9
        if exporter:
            export(4)

        # A final checkpoint can regenerate summaries after an interrupted output write.
        (partial / "load.json").unlink()
        subprocess.run([executable, path, "--resume", partial / "frame_000003"], check=True)
        assert json.loads((partial / "load.json").read_text()) == report

        fork = root / "fork"
        config["output"] = str(fork)
        config["load"]["total-force"] = 10
        path.write_text(json.dumps(config))
        assert subprocess.run([executable, path, "--resume", source]).returncode != 0
        assert not list(fork.glob("frame_*"))
        config["load"]["total-force"] = 9
        path.write_text(json.dumps(config))
        subprocess.run([executable, path, "--resume", source], check=True)
        assert [f.name for f in fork.glob("frame_*")] == ["frame_000003"]
        if exporter:
            export(1)
            archive = (fork / "load.abc").read_bytes()
            (fork / "frame_000003/state.u").write_bytes(b"truncated")
            assert subprocess.run([exporter, path]).returncode != 0
            assert (fork / "load.abc").read_bytes() == archive

        # Along z, vertices 2 and 5 carry the load; the other four form the support.
        output = root / "z"
        config["load"]["axis"] = "z"
        config["output"] = str(output)
        path.write_text(json.dumps(config))
        subprocess.run([executable, path], check=True)
        report = json.loads((output / "load.json").read_text())
        assert report["bottom_vertices"] == 4 and report["top_vertices"] == 2
        assert report["force_per_top_vertex"] == -4.5 and abs(report["bottom_reaction"] - 9) < 3e-6
        u = struct.unpack_from("=18d", (output / "deform0000.u").read_bytes(), 12)
        assert all(u[3*v + d] == 0 for v in (0, 1, 3, 4) for d in range(3))
        assert (u[8] + u[17]) / 2 < 0
        config["load"]["axis"] = "y"
        # A partial face-load equilibrium must not be published as an accepted state.
        failed = root / "failed"
        config.update({"output": str(failed), "solver-max-iter": 1, "solver-eps": 1e-14})
        path = root / "test.json"
        path.write_text(json.dumps(config))
        assert subprocess.run([executable, path]).returncode != 0
        assert not list(failed.glob("frame_*"))
        assert not (failed / "load.json").exists() and not (failed / "deform0000.u").exists()


if __name__ == "__main__":
    main(*sys.argv[1:])
