#include "OnyxEngine/Context/SDLDriver.h"

#include <stdexcept>

#include <SDL3/SDL.h>

OnyxEngine::Context::SDLDriver::SDLDriver(Window& p_window, const Settings::SDLDriverSettings& p_driverSettings) : m_window(p_window)
{
	CreateRenderer(p_driverSettings);

	m_isActive = true;
}

OnyxEngine::Context::SDLDriver::~SDLDriver()
{
	SDL_DestroyRenderer(m_sdlRenderer);
}

void OnyxEngine::Context::SDLDriver::RenderClear() const
{
	SDL_RenderClear(m_sdlRenderer);
}

void OnyxEngine::Context::SDLDriver::RenderCopy(SDL_Texture* p_texture) const
{
	SDL_RenderTexture(m_sdlRenderer, p_texture, nullptr, nullptr);
}

void OnyxEngine::Context::SDLDriver::RenderPresent() const
{
	SDL_RenderPresent(m_sdlRenderer);
}

SDL_Texture* OnyxEngine::Context::SDLDriver::CreateTexture(SDL_PixelFormat format, SDL_TextureAccess access, int width, int height) const
{
	return SDL_CreateTexture(m_sdlRenderer, format, access, width, height);
}

void OnyxEngine::Context::SDLDriver::DestroyTexture(SDL_Texture* p_sdlTexture)
{
	SDL_DestroyTexture(p_sdlTexture);
}

void OnyxEngine::Context::SDLDriver::CreateRenderer(const Settings::SDLDriverSettings& p_driverSettings)
{
	m_sdlRenderer = SDL_CreateRenderer(m_window.GetSDLWindow(), NULL);

	if (!m_sdlRenderer)
	{
		SDL_Quit();
		throw std::runtime_error("Failed to Init SDL Renderer");
	}

	SDL_SetRenderVSync(m_sdlRenderer, p_driverSettings.Vsync ? 1 : 0);
}

bool OnyxEngine::Context::SDLDriver::IsActive() const
{
	return m_isActive;
}

SDL_Renderer* OnyxEngine::Context::SDLDriver::GetRenderer() const
{
	return m_sdlRenderer;
}
