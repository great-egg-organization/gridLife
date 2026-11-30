#include "renderer.h"
#include "simConstants.h"
#include <cmath>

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

static sf::Color simplifiedCellColor(CellType type, float energy) {
  switch (type) {
  case LEAF:
    return sf::Color::Green;
  case BRANCH: {
    float intensity = energy * 20.0f + 20.0f;
    return sf::Color(intensity, intensity, intensity);
  }
  case SPROUT: {
    float brightness = std::min(energy * 0.01f, 1.0f);
    return sf::Color(255, 255, 255, 255 * brightness);
  }
  case ROOT:
    return sf::Color(0x8c, 0x5b, 0x32);
  case ANTENNA:
    return sf::Color::Blue;
  case SEED:
    return sf::Color::Yellow;
  default:
    return sf::Color::Transparent;
  }
}

void Renderer::render(const Block &block, sf::RenderTarget *target) {
  sf::VertexArray vertices(sf::PrimitiveType::Triangles);
  sf::FloatRect viewRect = sf::FloatRect(target->getView().getCenter() - 0.5f * target->getView().getSize(), target->getView().getSize());

  sf::Vector2i minCell{std::max(0, (int)std::floor(viewRect.position.x) - 1),
                       std::max(0, (int)std::floor(viewRect.position.y) - 1)};
  sf::Vector2i maxCell{std::min(sc::BLOCK_DIM.x, (int)std::ceil(viewRect.position.x + viewRect.size.x) + 1),
                       std::min(sc::BLOCK_DIM.y, (int)std::ceil(viewRect.position.y + viewRect.size.y) + 1)};

  int step = std::max(1, (int)std::ceil(std::max(viewRect.size.x / (float)target->getSize().x,
                                                 viewRect.size.y / (float)target->getSize().y)));

  for (int x = minCell.x; x < maxCell.x; x += step) {
    float width = (float)std::min(step, maxCell.x - x);
    for (int y = minCell.y; y < maxCell.y; y += step) {
      float height = (float)std::min(step, maxCell.y - y);
      sf::Vector2i pos{x, y};
      const CellCluster &cluster = block.getCluster(pos);
      float soilEnergy = cluster.lSoilEnergy[x % 32];
      float soilOrganicMatter = cluster.lSoilOrganicMatter[x % 32];
      std::uint8_t soilEnergyLevel = (std::uint8_t)(255.0f * std::clamp((soilEnergy - sc::NORMAL_SOIL_ENERGY_LEVEL) / (sc::LETHAL_SOIL_ENERGY - sc::NORMAL_SOIL_ENERGY_LEVEL), 0.0f, 1.0f));
      std::uint8_t organicMatterLevel = (std::uint8_t)(255.0f * std::min(soilOrganicMatter / sc::LETHAL_ORGANIC_MATTER, 1.0f));
      appendRectangle(vertices, sf::Vector2f((float)x, (float)y), sf::Vector2f(width, height), sf::Color(organicMatterLevel, soilEnergyLevel, 0));
    }
  }

  for (int x = minCell.x; x < maxCell.x; ++x) {
    for (int y = minCell.y; y < maxCell.y; ++y) {
      sf::Vector2i pos{x, y};
      const CellCluster &cluster = block.getCluster(pos);
      int cellIdx = x % 32;
      const CellType &type = cluster.lType[cellIdx];

      if (!type) {
        continue;
      }

      float energy = cluster.lEnergy[cellIdx];

      if (step > 1) {
        appendRectangle(vertices, sf::Vector2f((float)x, (float)y), sf::Vector2f(1.f, 1.f), simplifiedCellColor(type, energy));
        continue;
      }

      sf::Color branchColor(energy * 20.0f + 20.0f, energy * 20.0f + 20.0f, energy * 20.0f + 20.0f);

      for (int i = 0; i < 4; ++i) {
        if (((const char *)&cluster.energyDir)[cellIdx] & (1 << i)) {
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
        sf::Vector2f off = (sf::Vector2f)offsetFromBitmask(std::max<char>(((const char *)&cluster.parent)[cellIdx], 1));
        sf::Vector2f tmp{std::abs(off.x) * 0.5f, std::abs(off.y) * 0.5f};
        sf::Vector2f leafPos = sf::Vector2f{(float)x, (float)y} + sf::Vector2f{std::abs(tmp.perpendicular().x), std::abs(tmp.perpendicular().y)} * 0.5f;
        appendEllipse(vertices, leafPos, 0.5f, tmp + sf::Vector2f{0.5f, 0.5f}, 12, sf::Color::Green);
        break;
      }
      case BRANCH:
				break;
      case SPROUT: {
        float brightness = std::min(energy * 0.01f, 1.0f);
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
      case SEED: {
        appendEllipse(vertices, sf::Vector2f(x, y), 0.25f, sf::Vector2f{1.f, 1.f}, 8, sf::Color::Yellow);
        break;
      }
      }
    }
  }

  target->draw(vertices);
}

#endif
