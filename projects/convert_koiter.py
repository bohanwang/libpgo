"""Print native libpgo Koiter fields for a fit_micro plane-stress shell."""
import argparse
import json
import math


def native_koiter(young, poisson, thickness):
    if not (math.isfinite(young) and young > 0 and 0 <= poisson < 0.5
            and math.isfinite(thickness) and thickness > 0):
        raise ValueError("Expected finite E > 0, 0 <= nu < 0.5 and h > 0.")
    nu = poisson / (1 + poisson)
    bending = young * (1 + nu) / (1 + poisson)
    return {
        "elastic-material": "koiter-stvk",
        "shell-youngs-modulus": bending / 4,
        "shell-poisson-ratio": nu,
        "shell-bending-youngs-modulus": bending,
        "shell-bending-poisson-ratio": nu,
        "shell-thickness": thickness,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("young", "poisson", "thickness"):
        parser.add_argument(name, type=float)
    args = parser.parse_args()
    print(json.dumps(native_koiter(args.young, args.poisson, args.thickness), indent=2))
