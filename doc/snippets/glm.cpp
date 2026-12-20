#include "toofus-gate/glm/glm.hpp"
#include "toofus-gate/glm/gtc/matrix_transform.hpp" // translate, rotate, perspective...
#include "toofus-gate/glm/gtc/type_ptr.hpp"         // value_ptr
#include <iostream>

int main() {
  glm::mat4 model = glm::translate(glm::mat4(1.0f), glm::vec3(1.0f, 0.0f, 0.0f));
  model           = glm::rotate(model, glm::radians(90.0f), glm::vec3(0.0f, 0.0f, 1.0f));
  glm::vec4 p     = model * glm::vec4(1.0f, 0.0f, 0.0f, 1.0f);
  std::cout << p.x << ' ' << p.y << ' ' << p.z << '\n';

  glm::mat4 view = glm::lookAt(glm::vec3(3.0f), glm::vec3(0.0f), glm::vec3(0.0f, 0.0f, 1.0f));
  glm::mat4 proj = glm::perspective(glm::radians(45.0f), 4.0f / 3.0f, 0.1f, 100.0f);
  glm::mat4 mvp  = proj * view * model;
  const float *data = glm::value_ptr(mvp); // glUniformMatrix4fv(location, 1, GL_FALSE, data)
  return data == nullptr;
}
