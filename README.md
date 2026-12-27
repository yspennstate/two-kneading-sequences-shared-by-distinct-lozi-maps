# Two kneading sequences shared by distinct Lozi maps

[Paper (PDF)](two-kneading-sequences-shared-by-distinct-lozi-maps.pdf)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25116346.svg)](https://doi.org/10.5281/zenodo.25116346)

Yitzchak Shmalo

Archived on Zenodo: https://doi.org/10.5281/zenodo.25116346

Current version on Zenodo: https://doi.org/10.5281/zenodo.25160503

## Abstract

For Lozi maps in the parameter region of Misiurewicz, Berger et al. asked whether any two distinct kneading
sequences determine the parameter pair. We give two Lozi maps with different parameters, near
(1.792374, 0.238429) and (1.748749, 0.354071), and two distinct sequences that are kneading sequences of both
maps. So the question has a negative answer as stated. The arc-code parts of the two sequences have length three,
and the case of the rightmost and leftmost turning points of the first fold, which motivates the question, is not
affected. The proof reduces each sequence to one equation in the eigenvalues of the fixed point and locates the two
common solutions by a contraction argument in exact rational interval arithmetic, with a second existence proof by the
Poincaré–Miranda theorem.

## Files

- `two-kneading-sequences-shared-by-distinct-lozi-maps.tex`, `.pdf`: the paper.
- `check_enclosures.py`: exact rational interval evaluation of the two contraction squares, every sign condition, and
  the Poincaré–Miranda face signs (Python 3, standard library only). Run `python3 check_enclosures.py`.
- `CHECK.log`: its output.

## Reference

The question is Question 12 of P. Berger et al., *Hénon maps: a list of open problems*, Arnold Math. J. 10 (2024),
585–620, https://doi.org/10.1007/s40598-024-00252-x.
