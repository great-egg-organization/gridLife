add_executable(gridLife "main.cpp" "block.cpp" "automaticRerunSystem.cpp" "renderer.cpp" "statistics.cpp")

if (interactive_sim)
	target_link_libraries(gridLife SFML::System SFML::Window SFML::Graphics)
endif()
