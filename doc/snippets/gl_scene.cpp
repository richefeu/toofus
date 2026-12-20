#include <GL/glut.h> // before glTools.hpp. With macOS: <GLUT/glut.h> or freeglut

#include "glTools.hpp"
#include "glutTools.hpp"

int width = 600, height = 400;
glTextZone textZone(&width, &height);
glColorBar colorBar;
ColorTable table;
glInputBox input(&width, &height);
double radius = 0.5;

void display() {
  glTools::clearBackground(true); // a vertical gradient
  glMatrixMode(GL_MODELVIEW);
  glLoadIdentity();
  gluLookAt(3, 3, 3, 0, 0, 0, 0, 0, 1);

  glShape::frame(vec3r(0, 0, 0)); // axes x, y and z
  glShape::sphere((float)radius, 3);
  glShape::arrow(vec3r(0, 0, 0), vec3r(1, 1, 0));

  textZone.draw();
  colorBar.show(width, height, table);
  if (input.inputMode) input.render();
  glutSwapBuffers();
}

void keyboard(unsigned char key, int, int) {
  if (input.inputMode) {
    input.keyboard(key);
    return;
  }
  if (key == 'q') exit(0);
  if (key == 'r') input.start("radius", []() { radius = atof(input.inputText.c_str()); });
}

void reshape(int w, int h) {
  width  = w;
  height = h;
  glViewport(0, 0, w, h);
  glMatrixMode(GL_PROJECTION);
  glLoadIdentity();
  gluPerspective(45.0, (double)w / h, 0.1, 20.0);
}

int main(int argc, char *argv[]) {
  glutInit(&argc, argv);
  glutInitDisplayMode(GLUT_RGB | GLUT_DOUBLE | GLUT_DEPTH);
  glutInitWindowSize(width, height);
  glutCreateWindow("toofus");
  glutDisplayFunc(display);
  glutKeyboardFunc(keyboard);
  glutReshapeFunc(reshape);

  glEnable(GL_DEPTH_TEST);
  glText::init(); // builds the font
  textZone.addLine("press r to change the radius, q to quit");
  table.setMinMax(0.0f, 1.0f);
  glutMainLoop();
  return 0;
}
