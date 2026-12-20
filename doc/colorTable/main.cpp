#include "ColorTable.hpp"
#include <iostream>

int main() {
    // Create a ColorTable object for each color table option
    ColorTable ct_all_black(ALL_BLACK);
    ColorTable ct_vis5d(VIS5D);
    ColorTable ct_matlab_jet(MATLAB_JET);
    ColorTable ct_samcet(SAMCET);
    ColorTable ct_rainbow(RAINBOW);
    ColorTable ct_emc2000(EMC2000);
    ColorTable ct_blue_red_yellow_white(BLUE_RED_YELLOW_WHITE);
    ColorTable ct_matlab_hot(MATLAB_HOT);
    ColorTable ct_matlab_pink(MATLAB_PINK);
    ColorTable ct_grayscale(GRAYSCALE);
    ColorTable ct_all_white(ALL_WHITE);
    ColorTable ct_matlab_hsv(MATLAB_HSV);
    ColorTable ct_spectrum(SPECTRUM);
    ColorTable ct_matlab_bone(MATLAB_BONE);
    ColorTable ct_matlab_spring(MATLAB_SPRING);
    ColorTable ct_matlab_summer(MATLAB_SUMMER);
    ColorTable ct_matlab_autumn(MATLAB_AUTUMN);
    ColorTable ct_matlab_winter(MATLAB_WINTER);
    ColorTable ct_matlab_cool(MATLAB_COOL);
    ColorTable ct_matlab_copper(MATLAB_COPPER);
    ColorTable ct_random(RANDOM);

    // Set the size of each color table to 256
    ct_all_black.setSize(256);
    ct_vis5d.setSize(256);
    ct_matlab_jet.setSize(256);
    ct_samcet.setSize(256);
    ct_rainbow.setSize(256);
    ct_emc2000.setSize(256);
    ct_blue_red_yellow_white.setSize(256);
    ct_matlab_hot.setSize(256);
    ct_matlab_pink.setSize(256);
    ct_grayscale.setSize(256);
    ct_all_white.setSize(256);
    ct_matlab_hsv.setSize(256);
    ct_spectrum.setSize(256);
    ct_matlab_bone.setSize(256);
    ct_matlab_spring.setSize(256);
    ct_matlab_summer.setSize(256);
    ct_matlab_autumn.setSize(256);
    ct_matlab_winter.setSize(256);
    ct_matlab_cool.setSize(256);
    ct_matlab_copper.setSize(256);
    ct_random.setSize(256);

    // Rebuild each color table
    ct_all_black.Rebuild();
    ct_vis5d.Rebuild();
    ct_matlab_jet.Rebuild();
    ct_samcet.Rebuild();
    ct_rainbow.Rebuild();
    ct_emc2000.Rebuild();
    ct_blue_red_yellow_white.Rebuild();
    ct_matlab_hot.Rebuild();
    ct_matlab_pink.Rebuild();
    ct_grayscale.Rebuild();
    ct_all_white.Rebuild();
    ct_matlab_hsv.Rebuild();
    ct_spectrum.Rebuild();
    ct_matlab_bone.Rebuild();
    ct_matlab_spring.Rebuild();
    ct_matlab_summer.Rebuild();
    ct_matlab_autumn.Rebuild();
    ct_matlab_winter.Rebuild();
    ct_matlab_cool.Rebuild();
    ct_matlab_copper.Rebuild();
    ct_random.Rebuild();

    // Save each color table to a PPM image file
    ct_all_black.savePpm("color_table_all_black.ppm");
    ct_vis5d.savePpm("color_table_vis5d.ppm");
    ct_matlab_jet.savePpm("color_table_matlab_jet.ppm");
    ct_samcet.savePpm("color_table_samcet.ppm");
    ct_rainbow.savePpm("color_table_rainbow.ppm");
    ct_emc2000.savePpm("color_table_emc2000.ppm");
    ct_blue_red_yellow_white.savePpm("color_table_blue_red_yellow_white.ppm");
    ct_matlab_hot.savePpm("color_table_matlab_hot.ppm");
    ct_matlab_pink.savePpm("color_table_matlab_pink.ppm");
    ct_grayscale.savePpm("color_table_grayscale.ppm");
    ct_all_white.savePpm("color_table_all_white.ppm");
    ct_matlab_hsv.savePpm("color_table_matlab_hsv.ppm");
    ct_spectrum.savePpm("color_table_spectrum.ppm");
    ct_matlab_bone.savePpm("color_table_matlab_bone.ppm");
    ct_matlab_spring.savePpm("color_table_matlab_spring.ppm");
    ct_matlab_summer.savePpm("color_table_matlab_summer.ppm");
    ct_matlab_autumn.savePpm("color_table_matlab_autumn.ppm");
    ct_matlab_winter.savePpm("color_table_matlab_winter.ppm");
    ct_matlab_cool.savePpm("color_table_matlab_cool.ppm");
    ct_matlab_copper.savePpm("color_table_matlab_copper.ppm");
    ct_random.savePpm("color_table_random.ppm");
    
    // shell command to convert in png and to rotate
    // for f in *.ppm; do convert $f -rotate 90 ${f%.*}.png; done

    return 0;
}
