#pragma once

#include <cstdint>
#include <memory>

#include <SDL3/SDL.h>

#include <OnyxCore/Context.h>
#include <OnyxTools/Time/Clock.h>

#include "Game/Core/Game.h"

namespace Game::Core
{
	class Application
	{
	public:
		bool Initialize();
		void Shutdown();

		void OnEvent(SDL_Event& p_event);
		bool Iterate();

	private:
		static constexpr uint16_t SCREEN_W = 1280;
		static constexpr uint16_t SCREEN_H = 720;

		std::unique_ptr<OnyxCore::Context> m_context;
		std::unique_ptr<Game> m_game;
		OnyxTools::Time::Clock m_clock;
	};
}
