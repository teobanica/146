# The magnificent disorder inside solid helium-3

**Banica 2.2 and Claude 5.6**, December 2026

In solid helium-3 the atoms trade places from time to time, in small cycles of 2, 3, 4 or more atoms, and this decides the magnetism of the crystal. We write the partition function as an average over random permutations, where each cycle of the resulting permutation counts as -2, and we study the crystal in this way, at high temperature, at low temperature, and in a magnetic field.

Main results, with the known frequencies of the exchanges of 2, 3, 4 atoms, in millikelvins:

- At high temperature we compute the entropy by counting cycles on the true crystal, up to order 5. Between 5 and 12 mK, and with all the frequencies increased by 8%, this agrees up to 0.2% of ln 2 with the entropy hidden in the official temperature scale PLTS-2000.
- There is no order at high temperature, for exchanges of arbitrary length, under an explicit condition on their frequencies.
- For the spins up or down, and for exchanges of 2 atoms, of 3 atoms, and planar ones of 4 atoms, with arbitrary frequencies, the minimal energy is the smallest of 4 explicit numbers, corresponding to 4 orders.
- For helium-3 the best order is the observed one, up-up-down-down, with energy -0.45 mK per atom. This is still the best one with any number of colors, and with spins pointing in arbitrary directions.
- The true quantum energy is between -1.044 and -0.519 mK per atom.
- With exchanges of 6 atoms added, we compute exactly the magnetic field which aligns all the spins.
- We solve a model where any l atoms can trade places. For bosons the magnetization appears continuously for l = 2, 3, 4, and by a jump for l >= 5.

What is left open is mainly the order at low temperature in the true quantum crystal.

## Contents

The paper, as .pdf and .tex, and the programs, in Python and C.

| File | Content | Section |
|---|---|---|
| `small.py` | a periodic crystal with 16 atoms, exactly, for helium-3 and for bosons | 2 |
| `count.c` | counts the connected sets of exchanges, and computes the cumulants | 3 |
| `series.txt` | the results of `count.c`, up to order 5 | 3 |
| `use.py` | evaluates the cumulants, for given frequencies | 3 |
| `exact.py`, `piece.txt` | check of the cumulants with matrices, on a piece of the crystal | 3 |
| `entropy.py` | the entropy from the official scale, and from the cycles | 4 |
| `long.py` | the exchanges of 6 atoms, and their effect on the measurements | 5 |
| `theorems.py` | the numbers in the theorems | 6 |
| `octahedra.py` | the octahedra, the inequalities for the 4 orders, and the case of n colors, exactly | 7, 8 |
| `jump.c`, `jump.py` | simulation of the coloring model, and its transition temperature | 9 |
| `vectors.py`, `certificate.txt` | the sums of squares for spins in arbitrary directions, with fractions | 10 |
| `quantum.py` | the lower bound for the quantum energy, with integers | 10 |
| `dimers.py` | the upper bound for the quantum energy, exactly | 10 |
| `field.py` | the tilted orders in a magnetic field | 11 |
| `plots.py` | the coordinates for the pictures | |

In `series.txt` each line contains the order, the powers of a, b, K, F, then the coefficient in the cumulant, and the coefficient of h^2/2 in the cumulant with a magnetic field.

## Running the code

Python 3 with numpy, scipy and sympy, and a C compiler. For instance `python3 octahedra.py`. All the files should stay in the same folder.

For the cumulants, `gcc -O3 -march=native -o count count.c`. Then `./count 4 15` computes the order 4 in 15 seconds. For the order 5, `./count 5 15 r` with r = 0, 1, 2, 3 takes between 10 and 27 minutes for each r, and the 4 results must be added. The check with matrices is `python3 exact.py 10`, with `piece.txt` being the output of `./count 5 15 -1 1 10`.

For the simulation, `gcc -O3 -march=native -o jump jump.c -lm`, then `python3 jump.py 8 3000`.
