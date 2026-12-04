from pathlib import Path
import subprocess
import re

# Paths
ROOT = Path(__file__).resolve().parents[1]
EXE = ROOT.parent / "TumorDynRun"
OUT = ROOT / "runs" / "P110" / "example1"

TEMPLATE = OUT / "stable_eps1e-3" / "input.hcl"
template = TEMPLATE.read_text()

# Check solver
if not EXE.is_file():
    raise FileNotFoundError(EXE)

# Experiment settings: name, a0, R0, terminal time
cases = [
    ("stable",   0.25, 0.6, 15),
    ("critical", 0.50, 1.0, 150),
    ("unstable", 1.00, 1.5, 100),
]

eps_values = [1e-3, 1e-4, 1e-5]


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


for name, a0, R0, T in cases:
    for eps in eps_values:

        eps_name = f"1e{int(round(__import__('math').log10(eps)))}"
        folder = OUT / f"{name}_eps{eps_name}"

        # Preserve existing results
        if folder.exists():
            print(f"SKIP: {folder.name}", flush=True)
            continue

        folder.mkdir(parents=True)

        # Generate input file
        text = template
        text = set_parameter(text, "theta", a0)
        text = set_parameter(text, "init_eps", eps)
        text = set_parameter(text, "Tterm", T)

        # Update the parameter comment
        text = re.sub(
            r"c0=[^\s]+",
            f"c0={a0}",
            text,
        )

        (folder / "input.hcl").write_text(text)

        print(
            f"\nRUN: {name}, a0={a0}, "
            f"R0={R0}, eps={eps}, T={T}",
            flush=True,
        )

        # Run the C++ solver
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

print("\nBatch execution finished.")
print(f"Results directory: {OUT}")