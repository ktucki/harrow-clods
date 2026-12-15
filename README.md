# harrow-clods

Analysis code for the paper *Effect of the compliant tine disc coupling setting on surface heave,
soil displacement and fragmentation by a power harrow rotor* (Tucki et al., Scientific Reports, under revision).

The code processes the soil-bin records of a power harrow rotor whose tine disc is connected to the
shaft by a preloaded torsion spring (compliant coupling with a threshold torque) and calculates:

- the soil resistance torque and the disc lag angle in the soil phase of a run,
- the torque–lag characteristic of the coupling (threshold torque *M*0 and stiffness *k*α),
- the effective bite length and the change in lag angle between successive tine passes,
- the primary clods bounded by the tine trajectories of two adjacent counter-rotating rotors,
  for a rigid disc and with the measured disc lag.

## Use

```
pip install -r requirements.txt
python scripts/run_analysis.py DATA_DIR OUT_DIR
```

`DATA_DIR` contains the myRIO run files (.xlsx). The data are available from the corresponding
author on reasonable request.

## Author

Karol Tucki, Warsaw University of Life Sciences – SGGW (ORCID 0000-0001-7340-4100).

## License

MIT
