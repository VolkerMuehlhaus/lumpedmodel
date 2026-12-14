# Create lumped models from S-parameters

This is a collection of tools to convert S-parameters from RFIC EM simulation 
into a lumped model that can be used in all sorts of circuit simulation. 

## Inductor (two port, no center tap) from S2P data
[pi_from_s2p](./pi_from_s2p)

Simple narrowband model for 2-port inductors, extracted at a user defined target frequency.

[<img src="./doc/inductor_model.png" width="500" />](./doc/inductor_model.png)

## Inductor (two port) and center-tapped inductor (three port), wideband model with substrate network
[inductor_fit](./inductor_fit)

Fully automatic wideband fit up to and beyond self resonance, with oxide capacitance,
bulk silicon network and skin effect. Exports a SPICE or Spectre subcircuit.

[<img src="./inductor_fit/doc/inductor_fit_model.png" width="500" />](./inductor_fit/doc/inductor_fit_model.png)

## MIM capacitor from S2P data
[mim_from_s2p](./mim_from_s2p)

[<img src="./doc/mim_model.png" width="500" />](./doc/mim_model.png)

## Transmission line from S2P data
[rlgc_from_s2p](./rlgc_from_s2p)

[<img src="./doc/rlgc_segments.png" width="500" />](./doc/rlgc_segments.png)

## Any n-port, wideband model by vector fitting
[vector_fit](./vector_fit)

Rational fit of the whole frequency range with scikit-rf's vector fitting, for any number of ports, with passivity
enforcement. Exports a SPICE subcircuit and the S-parameters of the model for comparison with the data.

[<img src="./vector_fit/doc/vectorfit.png" width="500" />](./vector_fit/doc/vectorfit.png)

## Versions

Each tool has its own version (`__version__` in the script, shown by `--version`), so the version
stays with a script that is copied on its own. `inductor_fit` also writes it into the log and
the headers of the model files it generates. The `MINOR` part of `MAJOR.MINOR` is bumped for
fixes and new options, `MAJOR` when the command line or the output format changes incompatibly.

## Requirements

Python 3 with these libraries:

| library | needed by | license |
|---|---|---|
| [scikit-rf](https://scikit-rf.org) | all tools | BSD-3-Clause |
| [numpy](https://numpy.org) | all tools except mim_from_s2p | BSD-3-Clause |
| [matplotlib](https://matplotlib.org) | all tools (plots) | Matplotlib license (PSF-based) |
| [scipy](https://scipy.org) | inductor_fit, pi_from_s2p (also a scikit-rf dependency) | BSD-3-Clause |
| [packaging](https://packaging.pypa.io) | vector_fit (scikit-rf version check) | Apache-2.0 or BSD-2-Clause |
| [schemdraw](https://schemdraw.readthedocs.io) | only `inductor_fit/doc/draw_model.py` (schematic images) | MIT |

```
pip install scikit-rf numpy scipy matplotlib packaging
```

Tested with Python 3.13, scikit-rf 1.11.0 and 2.2.0, numpy 2.3.3, scipy 1.16.3, matplotlib 3.10.6.
mim_from_s2p needs version 1.1 or newer with scikit-rf 2.x.
vector_fit uses a different fit setting for scikit-rf older than 1.11.0.

## Related tools

lumpedmodel is one of several open-source tools for EM simulation of IHP SG13G2 layouts, from KLayout to S-parameters and circuit models. For an overview, see [Which tool for what](https://github.com/VolkerMuehlhaus/gds2palace_ihp_sg13g2/blob/main/doc/toolchain_overview.md).

## How to cite

If you use lumpedmodel in a publication, please cite it. The **Cite this repository** button on the GitHub repository page gives APA and BibTeX entries, generated from [CITATION.cff](./CITATION.cff).

Please also cite [scikit-rf](https://scikit-rf.org), which all tools build on. Its reference is listed in CITATION.cff.

## License

Copyright (C) 2026 Volker Muehlhaus <volker@muehlhaus.com>

This project is licensed under the GNU General Public License v3.0 or later, see [LICENSE](./LICENSE).

The required libraries (see [Requirements](#requirements)) are not included in this repository,
they are installed separately. Their licenses (BSD, MIT, Apache-2.0, Matplotlib/PSF-based) are
permissive and compatible with GPL-3.0.
