# Finding the contact between two shapes with `DeepNeuralNetwork.hpp`

```sh
make run          # about 30 s, writes data.js
open viewer.html  # xdg-open with Linux
```

`data.js` is provided, so `viewer.html` can be opened without running anything.
If you have never used `DANN`, begin with `../DANN_tutorial`.

## The idea

With smooth convex shapes, finding the contact point requires an iterative search: for each pair, at each time step.
But it is hard to **find** a contact, and very easy to **make** one: choose a normal `n`, take the point of the first
shape whose normal is `n`, the point of the second one whose normal is `-n`, and put them face to face, with the gap that
you want. The solution is exact because you have chosen it.

So we have as many solved problems as we want, for free, without any contact algorithm. The network learns the way back:

    relative position and rotation (x, y, cos, sin)  -->  normal (cos, sin)

It is enough: with the support function of the shape (`Pebble.hpp`), the normal gives the two points and the gap.

## Why it works so well

The gap is the **maximum**, over all the directions, of the distance between the two tangent lines. Two consequences:

- near a maximum, a small error on the direction gives a *very* small error on the gap (0.36 degree gives 0.00007 radius);
- a wrong direction always gives a gap that is too small. So the network **never misses a contact**. It can only see a
  contact a little too early.

## Results (default settings)

| First guess | Error on the normal | Error on the gap | Wrong after 10 Newton iterations |
|---|---|---|---|
| line of the centers | 9.5° | 0.047 | 86 of 100 000 |
| network | 0.36° (worst: 8.7°) | 0.00007 (worst: 0.005) | 0 |

In the drum, the network finds all the contacts (none is missed, 3 % are seen slightly too early), and the heap has the
same inclination as with the exact search. The two simulations are not identical grain by grain: such a system is chaotic.

## Is it useful?

Honestly, not for the speed in this simple 2D case: the network takes 1.4 µs, the exhaustive search 2.2 µs, and a few
Newton iterations from the line of the centers 0.24 µs. But Newton is sometimes wrong, and the network is a safe starting
point. The good recipe is thus **network + a few Newton iterations**: robust *and* exact. It should be more interesting
when the search is expensive (3D, shapes that are complex or that have no simple formula), which is not shown here.

Limits: the network only knows the shape it was trained with, both pebbles have the same size, and the shape is convex
(a non-convex one can have several contacts).

## Try it

- Change `e2` and `e3` in `Pebble.hpp` (the radius of curvature `h + h"` must remain positive, and `e1` puts the origin
  at the center of mass). What happens with sharper shapes?
- Add one Newton iteration after `guess` in the simulation.
- Add the ratio of the sizes as a fifth input, to have pebbles of different sizes.
- In 3D: the normal has 3 components, and the relative rotation can be given by the 9 terms of a matrix.
