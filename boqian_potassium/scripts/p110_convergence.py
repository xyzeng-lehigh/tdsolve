from pathlib import Path
import subprocess
import re

ROOT = Path(__file__).resolve().parents[1]
EXE = ROOT.parent / "TumorDynRun"
BASE = ROOT / "runs" / "P110" / "example1"
OUT = ROOT / "runs" / "P110" / "convergence"

if not EXE.is_file():
    raise FileNotFoundError(EXE)


def set_parameter(text, name, value):
    pattern = rf"^(\s*{re.escape(name)}\s*=\s*).*$"
    result, count = re.subn(
        pattern,
        lambda m: m.group(1) + str(value),
        text,
        flags=re.MULTILINE,
    )

    if count != 1:
        raise ValueError(f"Cannot uniquely set {name}")

    return result


cases = ["stable", "unstable"]

settings = [
    (200, 0.01),
    (400, 0.01),
    (100, 0.005),
    (100, 0.0025),
]

for case in cases:

    template = (
        BASE / f"{case}_eps1e-4" / "input.hcl"
    ).read_text()

    for Nx, dt in settings:

        folder = OUT / f"{case}_Nx{Nx}_dt{dt}"

        if folder.exists():
            raise FileExistsError(
                f"Existing directory: {folder}"
            )

        folder.mkdir(parents=True)

        text = template
        text = set_parameter(text, "Nx", Nx)
        text = set_parameter(text, "dt_init", dt)
        text = set_parameter(text, "dt_max", dt)
        text = set_parameter(text, "dt_min", dt)

        (folder / "input.hcl").write_text(text)

        print(
            f"\nRUN: {case}, Nx={Nx}, dt={dt}",
            flush=True,
        )

        with (folder / "report").open("w") as log:
            result = subprocess.run(
                [str(EXE), "-i", "input.hcl"],
                cwd=folder,
                stdout=log,
                stderr=subprocess.STDOUT,
            )

        sol = folder / "sol.dat"

        if (
            result.returncode not in (0, 1)
            or not sol.exists()
            or sol.stat().st_size == 0
        ):
            raise RuntimeError(
                f"Simulation failed: {folder.name}"
            )

        print(
            f"OUTPUT GENERATED: {folder.name}",
            flush=True,
        )

print("\nConvergence runs finished.")
print(f"Results directory: {OUT}")