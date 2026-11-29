#include "renderer.h"
#include "simConstants.h"

#ifdef INTERACTIVE_SIM

static void appendTriangle(sf::VertexArray &vertices, sf::Vector2f a, sf::Vector2f b, sf::Vector2f c, sf::Color color) {
  vertices.append(sf::Vertex{a, color});
  vertices.append(sf::Vertex{b, color});
  vertices.append(sf::Vertex{c, color});
}

static void appendRectangle(sf::VertexArray &vertices, sf::Vector2f position, sf::Vector2f size, sf::Color color) {
  appendTriangle(vertices, position, position + sf::Vector2f{size.x, 0.f}, position + size, color);
  appendTriangle(vertices, position, position + size, position + sf::Vector2f{0.f, size.y}, color);
}

static void appendEllipse(sf::VertexArray &vertices, sf::Vector2f position, float radius, sf::Vector2f scale, int pointCount, sf::Color color) {
  constexpr float PI = 3.141592654f;
  sf::Vector2f center = position + sf::Vector2f{radius * scale.x, radius * scale.y};
  for (int i = 0; i < pointCount; ++i) {
    float angleA = i * 2 * PI / pointCount - PI / 2;
    float angleB = (i + 1) * 2 * PI / pointCount - PI / 2;
    sf::Vector2f a = center + sf::Vector2f{std::cos(angleA) * radius * scale.x, std::sin(angleA) * radius * scale.y};
    sf::Vector2f b = center + sf::Vector2f{std::cos(angleB) * radius * scale.x, std::sin(angleB) * radius * scale.y};
    appendTriangle(vertices, center, a, b, color);
  }
}

void Renderer::render(const Block &block, sf::RenderTarget *target) {
  sf::VertexArray vertices(sf::PrimitiveType::Triangles);
  sf::FloatRect viewRect = sf::FloatRect(target->getView().getCenter() - 0.5f * target->getView().getSize(), target->getView().getSize());
  sf::IntRect relevantCells;
  relevantCells.position = sf::Vector2i{std::max(0, (int)(viewRect.position.x - 1)), std::max(0, (int)(viewRect.position.y - 1))};
  relevantCells.size = sf::Vector2i{
		std::min(sc::BLOCK_DIM.x - relevantCells.position.x,(int)(viewRect.position.x + viewRect.size.x + 1)),
		std::min((int)sc::BLOCK_DIM.y - relevantCells.position.y, (int)(viewRect.position.y + viewRect.size.y + 1))
	};

	for (int x = relevantCells.position.x; x < relevantCells.position.x + relevantCells.size.x; ++x) {
    for (int y = relevantCells.position.y; y < relevantCells.position.y + relevantCells.size.y; ++y) {
    	sf::Vector2i pos{x, y};
      float soilEnergy = block.getCluster(pos).lSoilEnergy[pos.x % 32];
      float soilOrganicMatter = block.getCluster(pos).lSoilOrganicMatter[pos.x % 32];
      std::uint8_t soilEnergyLevel = (std::uint8_t)(255.0f * std::clamp((soilEnergy - sc::NORMAL_SOIL_ENERGY_LEVEL) / (sc::LETHAL_SOIL_ENERGY - sc::NORMAL_SOIL_ENERGY_LEVEL), 0.0f, 1.0f));
      std::uint8_t organicMatterLevel = (std::uint8_t)(255.0f * std::min(soilOrganicMatter / sc::LETHAL_ORGANIC_MATTER, 1.0f));
      appendRectangle(vertices, sf::Vector2f((float)x, (float)y), sf::Vector2f(1.f, 1.f), sf::Color(organicMatterLevel, soilEnergyLevel, 0));
    }
	}

  for (int x = relevantCells.position.x; x < relevantCells.position.x + relevantCells.size.x; ++x) {
    for (int y = relevantCells.position.y; y < relevantCells.position.y + relevantCells.size.y; ++y) {
      sf::Vector2i pos{x, y};
      const CellType &type = block.getCluster(pos).lType[pos.x % 32];

      if (!type) {
        continue;
      }

      float intensity = block.getCluster(pos).lEnergy[pos.x%32] * 20.0f + 20.0f;
      sf::Color branchColor(intensity, intensity, intensity);

      for (int i = 0; i < 4; ++i) {
        if (((const char *)&block.getCluster(pos).energyDir)[pos.x % 32] & (1 << i)) {
          constexpr float CONNECTION_THICKNESS = 0.7f;
          sf::Vector2f ctp(x + 0.5f, y + 0.5f);
          sf::Vector2f off = (sf::Vector2f)offsetFromBitmask(1 << i);
          appendTriangle(vertices,
            -0.5f * CONNECTION_THICKNESS * off.perpendicular() + ctp,
            off + ctp,
            0.5f * CONNECTION_THICKNESS * off.perpendicular() + ctp,
            branchColor);
        }
      }

      switch (type) {
      case NONE:
        break;
      case LEAF: {
        sf::Vector2f off = (sf::Vector2f)offsetFromBitmask(std::max<char>(((const char *)&block.getCluster(pos).parent)[pos.x % 32], 1));
        sf::Vector2f tmp{std::abs(off.x) * 0.5f, std::abs(off.y) * 0.5f};
        sf::Vector2f leafPos = sf::Vector2f{(float)x, (float)y} + sf::Vector2f{std::abs(tmp.perpendicular().x), std::abs(tmp.perpendicular().y)} * 0.5f;
        appendEllipse(vertices, leafPos, 0.5f, tmp + sf::Vector2f{0.5f, 0.5f}, 12, sf::Color::Green);
        break;
      }
      case BRANCH:
				break;
      case SPROUT: {
        float brightness = std::min(block.getCluster(pos).lEnergy[pos.x%32]*0.33f/sc::CELL_CREATE_COSTS[BRANCH], 1.0f);
        appendEllipse(vertices, sf::Vector2f(x, y), 0.5f, sf::Vector2f{1.f, 1.f}, 12, sf::Color(255, 255, 255, 255 * brightness));
        break;
      }
      case ROOT: {
        appendRectangle(vertices, sf::Vector2f((x + 0.15f), (y + 0.15f)), sf::Vector2f(0.7f, 0.7f), sf::Color(0x8c, 0x5b, 0x32));
        break;
      }
      case ANTENNA: {
        appendEllipse(vertices, sf::Vector2f(x, y), 0.35f, sf::Vector2f{1.f, 1.f}, 12, sf::Color::Blue);
        break;
      }
      }
    }
  }

  target->draw(vertices);
}

#endif
