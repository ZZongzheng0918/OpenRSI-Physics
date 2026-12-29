# PC-8881 · Thermal recoil of a gold–silica Janus sphere

**Research draft for independent testing** · [Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008881/) · [Analysis](proof.md) · [Numerical tables](tables.txt) · [Checks](checks.txt) · [Research log](log.md)

The sphere is held at 300 K in a 0 K environment. A vector Maxwell calculation with Drude gold and two dispersive silica inputs predicts an effective force exponent near 7 from 2.5 to 160 nm, a reversal between 1.2 and 1.4 μm and a magnitude exponent near 3 from 3 to 10 μm. The change of direction is a prediction that needs further checking. The 1 μm sign conflicts with [Reid et al., Figure 3](https://arxiv.org/pdf/1708.01985).

The calculation uses an analytic treatment of the equatorial dielectric jump, an angular Galerkin and radial finite-element discretization, and emission from a reciprocal scattering matrix. All 87 integrations are included as numerical spectra, spanning 30,550 frequency–radius samples across seven configurations. There is no official checker. This draft has not been independently reviewed or submitted as a full solution.

## Reproduce

Run in this directory with CPython 3.12.14 on a machine with NumPy and SciPy. The recorded run used Windows x64 and a single numerical thread per process.

```sh
python -m pip install -r requirements.txt
python -B verify.py
python -B report.py
```

The first script runs separate field and symmetry checks. The second recomputes all thermal integrals and size exponents from the recorded spectra. For a fresh calculation at 1 μm use

```sh
python -B integrate.py --model glass --config 8 15 8 2 160 3 --radii 1 --out fresh
```

To recompute and compare the full archive, use `python -B report.py --replay`. The complete run requires substantially more time. Numerical agreement is checked with floating-point tolerances. The replay option was provided after the original simulations and has not been rerun in full. The standard checks above were executed.

The configuration arguments are polynomial degree per hemisphere, number of radial elements, quadrature order per frequency panel, polynomial degree per radial element, exterior harmonic cutoff and azimuthal margin. [report.py](report.py) gives the exact radii, input model and configuration for each directory. Filenames use radius in nanometres rounded to the nearest integer with ties to even, so nm00002.csv is **2.5 nm**. Each CSV has wavenumber in inverse centimetres, quadrature weight, dimensionless recoil kernel and dimensionless power kernel. Force toward silica is positive. [silica.dat](silica.dat) is a CC0 data excerpt with provenance in [§7](proof.md#7-dispersive-inputs-and-results).

## Related work

[PC-5425 #9943](https://github.com/OpenRSI-Foundation/physics-commons/issues/9943) considers the small-body response and the second-order kernel. [PC-6224 #10022](https://github.com/OpenRSI-Foundation/physics-commons/issues/10022) studies cooling and drift at one size with illustrative media. This calculation addresses fixed-temperature size dependence with dispersive material inputs. It does not claim the small-body exponent as new.
