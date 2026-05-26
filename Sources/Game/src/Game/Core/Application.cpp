#include "Game/Core/Application.h"

bool Game::Core::Application::Initialize()
{
	m_context = std::make_unique<OnyxEngine::Core::Context>(
		OnyxEngine::Context::Settings::WindowSettings{ "MinecraftClone | ObsidianGL", SCREEN_W, SCREEN_H },
		OnyxEngine::Context::Settings::SDLDriverSettings{ false });

	m_game = std::make_unique<Game>(*m_context);

	return true;
}

void Game::Core::Application::Shutdown()
{
	m_game.reset();
	m_context.reset();
}

void Game::Core::Application::OnEvent(SDL_Event& p_event)
{
	m_game->OnEvent(p_event);
}

bool Game::Core::Application::Iterate()
{
	m_game->PreUpdate();
	m_game->Update(m_clock.GetDeltaTime());
	m_game->PostUpdate();
	m_clock.Update();

	return m_context->Window->IsActive();
}
