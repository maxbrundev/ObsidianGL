#include "OnyxWindowing/Context/SDLDisplay.h"

#include <SDL3/SDL_render.h>

#include <ObsidianGL/ObsidianGL.h>

OnyxWindowing::Context::SDLDisplay::SDLDisplay(SDLDriver& p_driver, uint16_t p_width, uint16_t p_height) :
m_driver(p_driver),
m_displayTexture(nullptr),
m_size({ p_width, p_height })
{
	ObsidianGL::Initialize(p_width, p_height);
	m_displayTexture = m_driver.CreateTexture(SDL_PIXELFORMAT_RGBA8888, SDL_TEXTUREACCESS_STREAMING, p_width, p_height);
}

OnyxWindowing::Context::SDLDisplay::~SDLDisplay()
{
	if (m_displayTexture)
	{
		m_driver.DestroyTexture(m_displayTexture);
		m_displayTexture = nullptr;
	}
	ObsidianGL::Shutdown();
}

void OnyxWindowing::Context::SDLDisplay::Clear() const
{
	m_driver.RenderClear();
}

void OnyxWindowing::Context::SDLDisplay::Compose() const
{
	ObsidianGL::Present();

	uint32_t* data = ObsidianGL::GetFrameBufferData();
	uint32_t pitch = ObsidianGL::GetFrameBufferPitch();

	if (data)
	{
		SDL_UpdateTexture(m_displayTexture, nullptr, data, static_cast<int>(pitch));
	}

	m_driver.RenderCopy(m_displayTexture);
}

void OnyxWindowing::Context::SDLDisplay::Present() const
{
	m_driver.RenderPresent();
}

void OnyxWindowing::Context::SDLDisplay::UpdateDisplayTexture(const void* p_data, uint32_t p_pitch) const
{
	SDL_UpdateTexture(m_displayTexture, nullptr, p_data, static_cast<int>(p_pitch));
}

void OnyxWindowing::Context::SDLDisplay::Resize(uint16_t p_width, uint16_t p_height)
{
	if (p_width == 0 || p_height == 0)
	{
		return;
	}

	ObsidianGL::Resize(p_width, p_height);

	if (m_displayTexture)
	{
		m_driver.DestroyTexture(m_displayTexture);
	}

	m_size = { p_width, p_height };
	m_displayTexture = m_driver.CreateTexture(SDL_PIXELFORMAT_RGBA8888, SDL_TEXTUREACCESS_STREAMING, p_width, p_height);
}

std::pair<uint16_t, uint16_t> OnyxWindowing::Context::SDLDisplay::GetSize() const
{
	return m_size;
}
