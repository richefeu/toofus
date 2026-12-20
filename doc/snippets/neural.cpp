#include "NeuralNetwork.hpp"
#include <iostream>

int main() {
  srand(1);
  NeuralNetwork nn(2, 6, 1, 0.5); // inputs, hidden nodes, outputs, learning rate

  std::vector<cvector> in = {{0, 0}, {0, 1}, {1, 0}, {1, 1}};
  std::vector<cvector> out = {{0}, {1}, {1}, {0}}; // XOR
  for (int epoch = 0; epoch < 20000; epoch++)
    for (size_t i = 0; i < in.size(); i++) nn.train(in[i], out[i]);

  nn.save("xor.txt");
  NeuralNetwork same("xor.txt"); // a trained network can be loaded
  for (size_t i = 0; i < in.size(); i++) {
    cvector answer(1); // must have the size of the output layer
    same.query(in[i], answer);
    std::cout << in[i][0] << " XOR " << in[i][1] << " = " << (answer[0] > 0.5) << '\n';
  }

  // Which inputs give 0.7?
  cvector wanted = {0.7}, found;
  double error = nn.backQuery(wanted, found);
  nn.query(found, wanted);
  std::cout << "found: " << (error < 1e-6 ? "yes" : "no") << ", output " << wanted[0] << '\n';
  return 0;
}
