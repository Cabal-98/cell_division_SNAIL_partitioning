# cell_division_SNAIL_partitioning

Stochastic simulation written for my Master's thesis in Physics (biophysics) at Sapienza University of Rome.

It studies how **noise in the partitioning of molecules at cell division** affects the
epithelial–mesenchymal transition (EMT) in a growing cell population.

## Model

Each cell carries the state of the SNAIL / miR-200 / ZEB regulatory circuit:

- SNAIL (external signal), miR-200, ZEB mRNA and ZEB protein;
- between divisions the circuit evolves deterministically (ODEs with Hill functions and
  microRNA–mRNA binding terms, integrated with a fixed time step);
- the time to the next division is drawn from a gamma distribution;
- at division the content of the mother cell is doubled (with duplication noise) and split between
  the two daughters with a fraction `r ~ |N(p, σ)|`, so `p` sets the asymmetry and `σ` the noise;
- when the population reaches `max_population` a random cell is removed, to keep the size constant.

Cells are classified as **epithelial**, **hybrid** or **mesenchymal** from their ZEB mRNA level,
and the simulation records how the fractions of the three phenotypes change over time.

Division modes (`division_mode`):

| mode | meaning |
|---|---|
| `indipendente` | each species is partitioned with its own random fraction |
| `unito` | the same fraction is used for all species |
| `nsym` | SNAIL and miR-200 split symmetrically, ZEB with noise |
| `csym` | SNAIL and miR-200 split with noise, ZEB symmetrically |
| `timetest` | like `indipendente`, used for timing runs (defaults to `p = 0.40`, `σ = 0.05` when both are passed as 0) |

## Files

- `cell_noise_MAIN.py`: main loop (divisions, population control, output)
- `cell_noise_FUNZIONI.py`: model functions (circuit dynamics, partitioning, phenotype count)
- `cell_noise_COSTANTI.py`: model parameters and the `p`/`σ` grid
- `cell_noise_LIBRERIE.py`: imports
- `SNAIL_*.sub`: HTCondor submit files used to run the parameter scan on a cluster, in a Docker container

## Running

```bash
python cell_noise_MAIN.py <ncells> <max_population> <tmax> <nprints> <p> <sigma> <run_number> <division_mode> <output_folder>
# example
python cell_noise_MAIN.py 100 25000 2000 40 0.40 0.05 0 unito 0
```

With `output_folder = 0` the results go to `./output/run<run_number>/...`: a text file with the
phenotype fractions over time and pickle files with the same series, for plotting.

The `.sub` files come from an earlier version of the script with fewer arguments.

Requirements: `numpy`, `scipy`, `matplotlib`, `tqdm`.

Code comments are in Italian.
