"""V6: the network is smooth in the density, and its automatic derivatives are its true derivatives.

CLAIM
  The wrong higher derivatives of V4 and V5 are properties of the function the network computes. They are not caused by
  kinks (ReLU-type activations) or by errors of automatic differentiation.

WHY IT IS EVIDENCE
  1. The activation modules are read off the loaded network.
  2. Kinks are searched for directly. Along a line through the ground-state density the curvature
     s(t) = d.H(p0 + t d).d is sampled from t = -0.02 to +0.02 (the size of the density change caused by a 0.1 Ha bump)
     in steps of 0.00025. At every point the second difference of s is formed with step 0.0005 and with step 0.00025.
     For a smooth function their ratio is 4. A kink inside the stencil gives 2 or less near the centre, or far above 4
     in the outer half; a jump of s gives 1.
  3. Orders 1 and 2 from automatic differentiation are compared with finite differences of the network energy alone.
  4. Order 3 is computed three numerical ways and by a third nested backward pass. The numerical routes agree with each
     other and the nested pass does not. Part 5 shows why: with the PyTorch version used here (2.4.1, CPU) the built-in
     layer norm returns a wrong third derivative under three nested backward passes, while the same layer written with
     basic operations is right. V5 therefore never uses a third backward pass.

ABOUT THE STEP SIZES AND PASS MARKS
  They were adjusted after a first version with a step of 0.01 failed: along directions with stiff content the network's
  energy leaves the parabola within a few thousandths, so a wide stencil measures its own truncation error.

PASS IF  no ReLU-type module; the ratio of second differences lies between 3.5 and 4.5 at every point, in both
         directions; order 1 within 1e-6 of the gradient norm; order 2 within 1e-5; the three numerical third
         derivatives within 1% of each other; the minimal layer-norm test reproduces the defect (built-in wrong by more
         than 1%, basic-operations version right to 1e-3).

Run: python -m validation.v6_smoothness [molecule]
"""
import sys
from collections import Counter

import numpy as np
import torch
import torch.nn.functional as F

from probe.system import System
from validation.checklist import start

NOT_SMOOTH = ("ReLU", "ReLU6", "LeakyReLU", "PReLU", "RReLU", "Hardtanh", "Hardswish", "Hardsigmoid", "Threshold")
SMOOTH = ("GELU", "SiLU", "Tanh", "Sigmoid", "Softplus", "ELU", "SELU", "CELU", "Mish", "Softmax")


def third_nested(s, d):
    c = s.p0.detach().clone().requires_grad_(True)
    s.sample.coeffs = c
    with torch.enable_grad():
        energy = s.network.net(s.sample)[0].sum()
        grad = torch.autograd.grad(energy, c, create_graph=True)[0]
        curvature = torch.autograd.grad(grad @ d, c, create_graph=True)[0] @ d
        value = torch.autograd.grad(curvature, c)[0] @ d
    s.sample.coeffs = c.detach()
    return float(value)


def layer_norm_test():
    """Third derivative of f(x) = w . layer_norm(A x): nested backward passes against a 7-point stencil on f."""
    gen = torch.Generator().manual_seed(0)
    n = 24
    a, w = torch.randn(
        n, n, generator=gen, dtype=torch.float64
    ) / n**0.5, torch.randn(n, generator=gen, dtype=torch.float64)
    x0, d = torch.randn(n, generator=gen, dtype=torch.float64), torch.randn(n, generator=gen, dtype=torch.float64)
    d = d / d.norm()

    def manual(z, eps=1e-5):
        mean = z.mean(dim=-1, keepdim=True)
        return (z - mean) / torch.sqrt(((z - mean) ** 2).mean(dim=-1, keepdim=True) + eps)

    out = {}
    for label, layer in (
        ("built-in layer norm", lambda z: F.layer_norm(z, (n // 2,))), ("layer norm from basic operations", manual)
    ):
        f = lambda x, layer=layer: (w * layer((a @ x).reshape(2, -1)).reshape(-1)).sum()  # noqa: E731
        x = x0.clone().requires_grad_(True)
        g = torch.autograd.grad(f(x), x, create_graph=True)[0]
        second = torch.autograd.grad(g @ d, x, create_graph=True)[0] @ d
        nested = float(torch.autograd.grad(second, x)[0] @ d)
        h = 2e-3
        e = {k: float(f(x0 + k * h * d)) for k in range(-3, 4)}
        numerical = (-e[3] + 8 * e[2] - 13 * e[1] + 13 * e[-1] - 8 * e[-2] + e[-3]) / (8 * h**3)
        out[label] = (nested, numerical, abs(nested - numerical) / abs(numerical))
    return out


if __name__ == "__main__":
    path, report, network, out = start("V6 smoothness and automatic differentiation", sys.argv)
    kinds = Counter(type(m).__name__ for m in network.net.modules())
    rough = {k: v for k, v in kinds.items() if k in NOT_SMOOTH}
    report.check(
        "no ReLU-type activation in the loaded network", not rough,
        f"activations found: { {k: v for k, v in kinds.items() if k in SMOOTH + NOT_SMOOTH} }; layer norms: "
        f"{sum(v for k, v in kinds.items() if 'LayerNorm' in k)}"
    )

    s = System(network, path)
    heavy = [i for i in range(s.mol.natm) if s.mol.atom_charge(i) > 1]
    v_ao, _ = s.bump(s.mol.atom_coords()[heavy[0]])
    d_real = s.project(s.vec(s.respond(v_ao, 0.02)["first_raw"]))
    torch.manual_seed(0)
    d_rand = s.project(torch.randn_like(s.p0))
    width, h = 0.02, 0.00025

    def curvature(p, d):
        return float(d @ s.hvp(p, d))

    g0 = s.gradient(s.p0)
    numbers = {}
    for label, d in (("real density response", d_real / d_real.norm()), ("random direction", d_rand / d_rand.norm())):
        # ---- kinks: second differences of the curvature with step 2h and step h at the same points
        count = int(round(width / h))
        t = h * np.arange(-count, count + 1)
        sc = np.array([curvature(s.p0 + float(x) * d, d) for x in t])
        coarse, fine = sc[4:] - 2 * sc[2:-2] + sc[:-4], sc[3:-1] - 2 * sc[2:-2] + sc[1:-3]
        ratio = coarse / fine
        report.check(
            f"no kinks along the {label}", bool(np.all((ratio > 3.5) & (ratio < 4.5))),
            f"ratio of second differences over {len(ratio)} points of the window -{width:g} to +{width:g}: "
            f"lowest {ratio.min():.3f}, median {np.median(ratio):.3f}, "
            f"highest {ratio.max():.3f} (smooth: 4); the curvature itself runs from {sc.min():.2f} to "
            f"{sc.max():.2f}, {sc[count]:.2f} at the ground state"
        )

        # ---- derivative ladder at the centre
        e = {k: s.energy(s.p0 + k * h * d) for k in range(-3, 4)}
        gd = {k: float(s.gradient(s.p0 + k * h * d) @ d) for k in range(-2, 3)}
        auto1, auto2, auto3 = float(g0 @ d), curvature(s.p0, d), third_nested(s, d)
        num1 = (-e[2] + 8 * e[1] - 8 * e[-1] + e[-2]) / (12 * h)
        num2 = (-e[2] + 16 * e[1] - 30 * e[0] + 16 * e[-1] - e[-2]) / (12 * h**2)
        third = {"energies": (-e[3] + 8 * e[2] - 13 * e[1] + 13 * e[-1] - 8 * e[-2] + e[-3]) / (8 * h**3),
                 "gradients": (-gd[2] + 16 * gd[1] - 30 * gd[0] + 16 * gd[-1] - gd[-2]) / (12 * h**2),
                 "Hessians": (curvature(s.p0 + h * d, d) - curvature(s.p0 - h * d, d)) / (2 * h)}
        report.check(
            f"first derivative along the {label}: energies against automatic",
            abs(num1 - auto1) < 1e-6 * float(g0.norm()),
            f"{num1:.8e} against {auto1:.8e} (|gradient| = {float(g0.norm()):.2f})"
        )
        report.check(
            f"second derivative along the {label}: energies against automatic", abs(num2 - auto2) < 1e-5 * abs(auto2),
            f"{num2:.8f} against {auto2:.8f}"
        )
        values = list(third.values())
        report.check(
            f"third derivative along the {label}: three numerical routes agree",
            (max(values) - min(values)) < 0.01 * abs(np.mean(values)),
            ", ".join(f"from {k} {x:.5f}" for k, x in third.items())
        )
        away = abs(auto3 - np.mean(values)) / abs(np.mean(values))
        print(
            f"   third nested backward pass gives {auto3:.5f}: {100 * away:.2f}% away from the numerical value "
            "(see the layer-norm test)"
        )
        numbers[label] = {
            "kink_ratio_lowest": float(ratio.min()), "kink_ratio_highest": float(ratio.max()), "first": (num1, auto1),
            "second": (num2, auto2), "third_numerical": third, "third_nested": auto3,
            "third_nested_relative_error": float(away)
        }

    ln = layer_norm_test()
    builtin, manual = ln["built-in layer norm"], ln["layer norm from basic operations"]
    report.check(
        "minimal test: PyTorch's built-in layer norm is wrong at third order", builtin[2] > 0.01 and manual[2] < 1e-3,
        f"built-in: nested {builtin[0]:.6f} against numerical {builtin[1]:.6f}; basic operations: nested "
        f"{manual[0]:.6f} against numerical {manual[1]:.6f} (torch {torch.__version__})"
    )
    report.number("directions", numbers)
    report.number("layer_norm_test", ln)
    report.close(out)
