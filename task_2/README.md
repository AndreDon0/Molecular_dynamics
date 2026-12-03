# Task 2

Run the uranium relaxation from the `task_2` directory.

```sh
/Applications/LAMMPS_GUI.app/Contents/bin/lmp -in relax.lmp -log data/relax.log
```

Heat the relaxed ideal crystal from 300 K to 2000 K at 10 K/ps, then hold at 2000 K for 10 ps.

```sh
/Applications/LAMMPS_GUI.app/Contents/bin/lmp -in heat.lmp -log data/heat.log
```

Open `data/heat.lammpstrj` in OVITO. The run saves one frame every 500 steps, so frame 340 is the start of the hold. `data/ideal_melt.data` stores the final state for cooling.

## Melting of the ideal crystal

The visual melting interval in OVITO was frames 342–346, corresponding to timesteps 171,000–173,000 (171–173 ps). It occurred during the 2,000 K hold. The mean measured temperature over the interval was 2,003 K. The measured temperatures at the two endpoint frames were 1,959 K and 2,104 K.

## Heating with vacancies

Remove four atoms from the original 216 sites (1.85% vacancies), relax at 300 K, then use the same heating schedule.

```sh
/Applications/LAMMPS_GUI.app/Contents/bin/lmp -in relax.lmp -log data/relax_vacancy.log \
  -var vacancies 4 -var trajectory data/relax_vacancy.lammpstrj \
  -var relaxed data/relaxed_uranium_vacancy.data
/Applications/LAMMPS_GUI.app/Contents/bin/lmp -in heat.lmp -log data/heat_vacancy.log \
  -var relaxed data/relaxed_uranium_vacancy.data -var trajectory data/heat_vacancy.lammpstrj \
  -var melt data/vacancy_melt.data
```

The visual melting interval for the vacancy run was frames 172–184, corresponding to timesteps 86,000–92,000 (86–92 ps). The mean measured temperature was 1,184 K. The endpoint frames were at 1,195 K and 1,256 K. The strongest rise in the [energy curve](data/heat_comparison.png) followed near the end of the visual interval, around 1,200–1,300 K.

## Cooling the melt

Both runs use `data/ideal_melt.data` and cool from 2,000 K to 300 K at 1 atm. The fast run uses 20 K/ps and the slow run uses 0.85 K/ps.

```sh
/Applications/LAMMPS_GUI.app/Contents/bin/lmp -in cool.lmp -log data/cool_fast.log
/Applications/LAMMPS_GUI.app/Contents/bin/lmp -in cool.lmp -log data/cool_slow.log \
  -var sample slow -var steps 2000000 -var stride 10000
```

The [cooling energy curves](data/cooling_energy.png) show a drop around 1,200–1,250 K at the slow rate. In OVITO, the first visible ordered rows appeared near the center of the displayed box at frame 92 (step 920,000, or 920 ps) in `data/cool_slow.lammpstrj`. The fast curve changes gradually. The final frames are 170 in `data/cool_fast.lammpstrj` and 200 in `data/cool_slow.lammpstrj`.

The PTM check in LAMMPS used the FCC, HCP, and BCC templates and an RMSD cutoff of 0.10. OVITO confirmed the counts at frame 170 for fast cooling and frame 200 for slow cooling.

| Final configuration | FCC | HCP | BCC | Other |
| --- | ---: | ---: | ---: | ---: |
| Fast cooling | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 216 (100.0%) |
| Slow cooling | 0 (0.0%) | 0 (0.0%) | 48 (22.2%) | 168 (77.8%) |

The same templates assigned all 216 atoms of the relaxed room-temperature α-U crystal to Other. Compare the atomic configurations in OVITO alongside the PTM counts.

## Radial distribution function

Use the ideal-crystal melting estimate of about 2,000 K to select 1,900 K and 2,100 K alongside the 300 K reference. Start the 1,900 K run from heating step 160,000 and the 2,100 K run from the saved melt. Equilibrate for 5 ps at 1 atm in NPT, then sample for 20 ps at fixed volume in NVT.

```sh
/Applications/LAMMPS_GUI.app/Contents/bin/lmp -in measure.lmp -log data/measure_300.log
/Applications/LAMMPS_GUI.app/Contents/bin/lmp -in measure.lmp -log data/measure_1900.log \
  -var temperature 1900 -var heat_step 160000
/Applications/LAMMPS_GUI.app/Contents/bin/lmp -in measure.lmp -log data/measure_2100.log \
  -var temperature 2100 -var source data/ideal_melt.data
```

The [RDF plot](data/rdf.png) averages four 5 ps blocks for each temperature. The main peak broadens and its height drops with heating. The liquid retains a broad near-neighbor peak, while the oscillations beyond it are weaker over the sampled range (up to 6 Å).

| Target temperature | Main peak position | Peak height | Full width at half maximum |
| --- | ---: | ---: | ---: |
| 300 K | 3.28 Å | 4.14 | 0.28 Å |
| 1,900 K | 3.23 Å | 2.20 | 1.05 Å |
| 2,100 K | 3.13 Å | 1.84 | 1.27 Å |

## Mean squared displacement and self-diffusion

The [MSD plot](data/msd.png) uses the same fixed-volume runs as the RDF plot and removes center-of-mass motion. At 300 K and 1,900 K the MSD fluctuates around 0.04 and 0.63 Å², respectively, over 5–20 ps. At 2,100 K it grows almost linearly and reaches 42.72 Å² at 20 ps.

For three-dimensional diffusion, the Einstein relation gives $D = \frac{1}{6}\,\mathrm{d}\langle\Delta r^2\rangle/\mathrm{d}t$. Fitting the 2,100 K trajectory over 5–20 ps gives a slope of 2.105 Å²/ps ($R^2 = 0.997$) and **$D = 3.51 \times 10^{-9}$ m²/s**. This estimate uses one liquid trajectory.
