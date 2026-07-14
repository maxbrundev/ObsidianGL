#include "OnyxWindowing/Context/Window.h"

#include <stdexcept>

#include <SDL3/SDL.h>

OnyxWindowing::Context::Window::Window(Device& p_device, const Settings::WindowSettings& p_windowSettings) :
m_device(p_device),
m_sdlWindow(nullptr),
m_title(p_windowSettings.Title),
m_size{p_windowSettings.Width, p_windowSettings.Height},
m_aspectRatio(static_cast<float>(p_windowSettings.Width) / static_cast<float>(p_windowSettings.Height)),
m_isFullscreen(p_windowSettings.FullScreen),
m_isActive(false),
m_cursorMode(Settings::ECursorMode::SHOW),
m_flags(0)
{
	m_flags |= m_isFullscreen ? SDL_WINDOW_FULLSCREEN : 0;
	m_flags |= p_windowSettings.Resizable ? SDL_WINDOW_RESIZABLE : 0;
	m_flags |= p_windowSettings.ExtraFlags;

	CreateSDLWindow();
	SetCursorMode(Settings::ECursorMode::SHOW);

	p_device.CloseEvent.AddListener(std::bind(&Window::SetClose, this));
	p_device.ResizeEvent.AddListener(std::bind(&Window::OnResizeWindow, this, std::placeholders::_1, std::placeholders::_2));
}

OnyxWindowing::Context::Window::~Window()
{
	SDL_DestroyWindow(m_sdlWindow);
}

void OnyxWindowing::Context::Window::CreateSDLWindow()
{
	m_sdlWindow = SDL_CreateWindow(m_title.c_str(), m_size.first, m_size.second, m_flags);

	if (!m_sdlWindow)
	{
		SDL_Quit();
		throw std::runtime_error("Failed to create SDL Window");
	}

	m_isActive = true;
}

void OnyxWindowing::Context::Window::OnResizeWindow(uint32_t p_width, uint32_t p_height)
{
	int width;
	int height;

	SDL_GetWindowSize(m_sdlWindow, &width, &height);

	m_size.first = width;
	m_size.second = height;

	m_aspectRatio = static_cast<float>(width) / static_cast<float>(height);

	ResizeEvent.Invoke(width, height);
}

void OnyxWindowing::Context::Window::SetClose()
{
	m_isActive = false;
}

void OnyxWindowing::Context::Window::SetCursorMode(Settings::ECursorMode p_cursorMode)
{
	m_cursorMode = p_cursorMode;

	if (p_cursorMode == Settings::ECursorMode::SHOW)
	{
		SDL_ShowCursor();
	}
	else
	{
		SDL_HideCursor();
	}
}

OnyxWindowing::Context::Settings::ECursorMode OnyxWindowing::Context::Window::GetCursorMode() const
{
	return m_cursorMode;
}

void OnyxWindowing::Context::Window::SetRelativeMouseMode(bool p_value) const
{
	SDL_SetWindowRelativeMouseMode(m_sdlWindow, p_value);
}

bool OnyxWindowing::Context::Window::GetRelativeMouseMode() const
{
	return SDL_GetWindowRelativeMouseMode(m_sdlWindow);
}

void OnyxWindowing::Context::Window::SetSize(uint32_t p_width, uint32_t p_height)
{
	m_size.first = p_width;
	m_size.second = p_height;

	m_aspectRatio = static_cast<float>(p_width) / static_cast<float>(p_height);

	SDL_SetWindowSize(m_sdlWindow, static_cast<int>(p_width), static_cast<int>(p_height));
}

void OnyxWindowing::Context::Window::SetTitle(const std::string& p_title)
{
	m_title = p_title;
	SDL_SetWindowTitle(m_sdlWindow, m_title.c_str());
}

uint64_t OnyxWindowing::Context::Window::GetWindowFlags() const
{
	return SDL_GetWindowFlags(m_sdlWindow);
}

void OnyxWindowing::Context::Window::Restore() const
{
	SDL_RestoreWindow(m_sdlWindow);
}

void OnyxWindowing::Context::Window::Hide() const
{
	SDL_HideWindow(m_sdlWindow);
}

bool OnyxWindowing::Context::Window::IsActive() const
{
	return m_isActive;
}

bool OnyxWindowing::Context::Window::isFullscreen() const
{
	return m_isFullscreen;
}

SDL_Window* OnyxWindowing::Context::Window::GetSDLWindow() const
{
	return m_sdlWindow;
}

float OnyxWindowing::Context::Window::GetAspectRatio() const
{
	return m_aspectRatio;
}

const std::pair<uint32_t, uint32_t>& OnyxWindowing::Context::Window::GetSize() const
{
	return m_size;
}