#include "automaticRerunSystem.h"
#include "block.h"
#include "simConstants.h"
#include <cstring>
#include <iostream>
#include <random>
#include <vector>

#ifdef INTERACTIVE_SIM
#include <SFML/Graphics.hpp>
#include <SFML/Window.hpp>
#include "renderer.h"

void doWindowEvents(sf::RenderWindow &win, sf::Vector2i &lastMousePos) {
  std::optional<sf::Event> event = win.pollEvent();
  while (event.has_value()) {
    if (event.value().is<sf::Event::Closed>()) {
      win.close();
    }
    if (event.value().is<sf::Event::MouseWheelScrolled>()) {
      sf::Event::MouseWheelScrolled e = *event.value().getIf<sf::Event::MouseWheelScrolled>();

      sf::View view = win.getView();
      sf::Vector2f newSize = view.getSize();
      newSize *= std::exp(-e.delta / 10.0f);
      view.setSize(newSize);
      win.setView(view);
    }
    if (event.value().is<sf::Event::MouseMoved>()) {
      sf::Event::MouseMoved e = *event.value().getIf<sf::Event::MouseMoved>();

      if (sf::Mouse::isButtonPressed(sf::Mouse::Button::Left)) {
        sf::View view = win.getView();
        sf::Vector2f newCenter = view.getCenter();
        sf::Vector2f diff = win.mapPixelToCoords(lastMousePos) - win.mapPixelToCoords(sf::Mouse::getPosition(win));
        newCenter += diff;
        view.setCenter(newCenter);
        win.setView(view);
      }

      lastMousePos = sf::Mouse::getPosition(win);
    }

    event = win.pollEvent();
  }
}

void interactiveSim() {
  sf::RenderWindow win;
  win.create(sf::VideoMode(sf::Vector2u(640, 640), 32), "BALLS");
  //win.setFramerateLimit(32);
  sf::Vector2i lastMousePos = sf::Mouse::getPosition(win);
  AutomaticRerunSystem simulation;
  Renderer renderer;

  {
    sf::View view = win.getView();
    view.setSize((sf::Vector2f)sc::BLOCK_DIM);
    view.setCenter(0.5f * (sf::Vector2f)sc::BLOCK_DIM);
    win.setView(view);
  }

  while (win.isOpen()) {
    doWindowEvents(win, lastMousePos);

    win.clear();
    renderer.render(*simulation.simulator, &win);
    win.display();
		
		for (int i=0; i < 1; ++i){
		  simulation.step();
		}
  }
}

int main() { interactiveSim(); }

#else
#include <chrono>
#include <cstdio>

void performanceTest() {
  AutomaticRerunSystem sim;
  using clock = std::chrono::steady_clock;
  auto last = clock::now();
  uint64_t updates = 0;
  while (true) {
    sim.step();
    ++updates;
    auto now = clock::now();
    double elapsed = std::chrono::duration<double>(now - last).count();
    if (updates >= 200) {
      std::printf("%.2f updates/s\n", updates / elapsed);
      std::fflush(stdout);
      last = now;
      updates = 0;
    }
  }
}

int main() { performanceTest(); }
#endif
