#pragma once

#ifdef INTERACTIVE_SIM

#include "block.h"
#include <SFML/Graphics.hpp>

struct Renderer {
  void render(const Block &block, sf::RenderTarget *target);
};

#endif
