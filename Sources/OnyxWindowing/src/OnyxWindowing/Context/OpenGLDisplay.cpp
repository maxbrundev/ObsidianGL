#include "OnyxWindowing/Context/OpenGLDisplay.h"

#include <stdexcept>
#include <string>

#include <SDL3/SDL.h>

OnyxWindowing::Context::OpenGLDisplay::OpenGLDisplay(SDL_Window* p_window, uint16_t p_width, uint16_t p_height)
	: m_window(p_window), m_glContext(nullptr), m_size({ p_width, p_height })
{
	m_glContext = SDL_GL_CreateContext(p_window);

	if (!m_glContext)
	{
		throw std::runtime_error(std::string("SDL_GL_CreateContext failed: ") + SDL_GetError());
	}

	SDL_GL_MakeCurrent(p_window, m_glContext);
	SDL_GL_SetSwapInterval(0);
}

OnyxWindowing::Context::OpenGLDisplay::~OpenGLDisplay()
{
	if (m_glContext)
	{
		SDL_GL_DestroyContext(m_glContext);
	}
}

void OnyxWindowing::Context::OpenGLDisplay::Clear() const
{
}

void OnyxWindowing::Context::OpenGLDisplay::Compose() const
{
}

void OnyxWindowing::Context::OpenGLDisplay::Present() const
{
	SDL_GL_SwapWindow(m_window);
}

void OnyxWindowing::Context::OpenGLDisplay::Resize(uint16_t p_width, uint16_t p_height)
{
	m_size = { p_width, p_height };
}

void OnyxWindowing::Context::OpenGLDisplay::UpdateDisplayTexture(const void*, uint32_t) const
{
}

std::pair<uint16_t, uint16_t> OnyxWindowing::Context::OpenGLDisplay::GetSize() const
{
	return m_size;
}
