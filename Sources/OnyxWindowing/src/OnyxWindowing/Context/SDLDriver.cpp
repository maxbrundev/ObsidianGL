#include "OnyxWindowing/Context/SDLDriver.h"

#include <stdexcept>

#include <SDL3/SDL.h>

OnyxWindowing::Context::SDLDriver::SDLDriver(Window& p_window, const Settings::SDLDriverSettings& p_driverSettings) : m_window(p_window)
{
	CreateRenderer(p_driverSettings);

	m_isActive = true;
}

OnyxWindowing::Context::SDLDriver::~SDLDriver()
{
	SDL_DestroyRenderer(m_sdlRenderer);
}

void OnyxWindowing::Context::SDLDriver::RenderClear() const
{
	SDL_RenderClear(m_sdlRenderer);
}

void OnyxWindowing::Context::SDLDriver::RenderCopy(SDL_Texture* p_texture) const
{
	SDL_RenderTexture(m_sdlRenderer, p_texture, nullptr, nullptr);
}

void OnyxWindowing::Context::SDLDriver::RenderPresent() const
{
	SDL_RenderPresent(m_sdlRenderer);
}

SDL_Texture* OnyxWindowing::Context::SDLDriver::CreateTexture(SDL_PixelFormat format, SDL_TextureAccess access, int width, int height) const
{
	return SDL_CreateTexture(m_sdlRenderer, format, access, width, height);
}

void OnyxWindowing::Context::SDLDriver::DestroyTexture(SDL_Texture* p_sdlTexture)
{
	SDL_DestroyTexture(p_sdlTexture);
}

void OnyxWindowing::Context::SDLDriver::CreateRenderer(const Settings::SDLDriverSettings& p_driverSettings)
{
	m_sdlRenderer = SDL_CreateRenderer(m_window.GetSDLWindow(), "software");

	if (!m_sdlRenderer)
	{
		m_sdlRenderer = SDL_CreateRenderer(m_window.GetSDLWindow(), NULL);
	}

	if (!m_sdlRenderer)
	{
		SDL_Quit();
		throw std::runtime_error("Failed to Init SDL Renderer");
	}

	SDL_Log("SDL Renderer: %s", SDL_GetRendererName(m_sdlRenderer));

	SDL_SetRenderVSync(m_sdlRenderer, p_driverSettings.Vsync ? 1 : 0);
}

bool OnyxWindowing::Context::SDLDriver::IsActive() const
{
	return m_isActive;
}

SDL_Renderer* OnyxWindowing::Context::SDLDriver::GetRenderer() const
{
	return m_sdlRenderer;
}
