#include "OBBpacker.hpp"
#include <iostream>

int main() {
  OBBPacker packer;
  packer.setContainerType(OBBPacker::CUBOID);
  packer.setContainerLength(10.0, 10.0, 10.0);
  packer.setOBBDimensions(2.0, 1.0, 0.5); // full lengths
  packer.setHomothetyRange(0.8, 1.2);
  packer.setNbOBBsTarget(100);
  packer.setSolidFractionTarget(0.2);
  packer.setNbTrialsMax(10000);
  packer.setPackingDirection(OBBPacker::Z);

  std::vector<OBB> obbs;
  packer.pack(obbs); // progress messages go to std::cerr
  packer.sort(obbs); // along the packing direction
  packer.save_pack("obbs.txt", obbs);
  std::cout << obbs.size() << " OBBs\n";
  return 0;
}
