# Tutorial: `DeepNeuralNetwork.hpp`

| File | What it does | Time |
|---|---|---|
| `1_first_steps.cpp` | The 6 steps of any use of the network: settings, creation, data, training, use, save. It learns a curve from noisy points. | 1 s |
| `2_cartpole.cpp` | The network learns **by itself** to swing up a pole on a cart, and to keep it in balance. | about 30 s |

```sh
make
./1_first_steps
./2_cartpole      # writes data.js
open viewer.html  # xdg-open with Linux
```

`data.js` is provided, so `viewer.html` can be opened without running anything.

## What is special in the second example?

There is **no data set and no teacher**. The program only contains the physics (`CartPole.hpp`) and a reward that is high
when the pole is upright. The motor acts in a frustrating way: to lift the pole, it must first be swung from one side to
the other, without leaving the rail. The network has to discover this, starting from random pushes.

It is tiny: 5 inputs, 2 layers of 32 neurons, 3 outputs. The sources are meant to be read from STEP 1 to STEP 7:

1. describe the state with numbers between -1 and 1, and say what is good (the reward)
2. play: ask the network the value of each action, and choose the best one
3. remember what happened (and its mirror image)
4. learn from a memory: the value of an action is its reward + the value of the best thing to do next
5. create the network
6. try, fail, learn, with less and less curiosity
7. check with situations that have not been used

With the default seed, the trained network succeeds for 100 % of 500 random starts. It also manages poles that it has
never seen (30 % longer: 60 %, 30 % shorter: 97 %, 2 times heavier: 100 %). With 5 other seeds, the result was from 98 to
100 % with the usual pole, but from 51 to 96 % with the longer one. The numbers also depend on the computer, because
`rand()` is not the same everywhere.

## What to remember for your own problems

- **Scale the inputs** (about -1 to 1). Nothing works well without that.
- Give an angle by its **cosine and sine**.
- `Neuron::set...` are **static**: they are shared by all the networks. Set the weights initialization *before* the
  creation of the network.
- `backProp` uses the state left by the last `feedForward`: always call them in this order, with the same inputs.
- To leave an output as it is, give its current value as the target.
- If the error explodes, divide the learning rate by 3. Decrease it during the training.
- Keep the **best** network (a `DANN` can simply be copied), not the last one.

## Try it

- Change `rewardOf`: can you make it stop 1 m to the right? Make the pole *rotate* as fast as possible?
- Reduce `FORCES`: more swings are needed. When does it fail?
- Remove the `mirrored` memories, or the `frozen` network, and look at the learning curve.
- Give different lengths of pole *during the training*: the result with the longer pole should improve.
