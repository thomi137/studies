
# Slides — Who Arrives first

This script solves the Newtonian Problam of who arrives first at the bottom using one out of four slides, each of which has a different geometry. The Problem can be stated in terms of Newtonian/Hamiltonian mechanics.

## Problem

In short: Here it is:


![Who gets to the bottom fastest?](img/slides.webp)



So slides.py simulates the four slides in the image
and animates a virtual race both with and without friction:
  1. Straight slide (inclined plane)
  2.  Roller-coaster-style slide, profile = cycloid (brachistochrone), with the same start and end points as 1
  3.  Slide with a dip and a hump ("ski jump")
  4.  Spiral slide (helix)

All start at the same height H and end at z = 0 (in the image, the
heights appear slightly different—here, they have been normalized for a fair comparison).

## Usage

```bash
python3 slides.py                         # writes rutschen.gif + rutschen_vergleich.png
python3 slides.py --anzeigen              # interactive window instead of files
python3 slides.py --mu 0.3 --zeitlupe 2   # half speed
python3 slides.py --keine-rollen          # slide 2 as a normal sliding track
python3 slides.py --nur-tabelle           # compute only, print the table
```

Requires: `numpy`, `matplotlib`, `pillow` (for the GIF).
