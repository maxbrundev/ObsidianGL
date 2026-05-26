#pragma once

#include <string>

#include <SDL3/SDL_video.h>

#include "OnyxEngine/Context/Device.h"

#include "OnyxEngine/Context/Settings/WindowSettings.h"
#include "OnyxEngine/Context/Settings/ECursorMode.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Context
{
	class ONYXENGINE_API Window
	{
	public:
		Eventing::Event<uint32_t, uint32_t> ResizeEvent;

		Window(Device& p_device, const Settings::WindowSettings& p_windowSettings);
		~Window();

		void Hide() const;
		void SetClose();
		void Restore() const;

		void SetCursorMode(Settings::ECursorMode p_cursorMode);
		Settings::ECursorMode GetCursorMode() const;

		void SetRelativeMouseMode(bool p_value) const;
		bool GetRelativeMouseMode() const;

		void SetSize(uint32_t p_width, uint32_t p_height);
		void SetTitle(const std::string& p_title);

		bool IsActive() const;
		bool isFullscreen() const;

		const std::pair<uint32_t, uint32_t>& GetSize() const;

		uint64_t GetWindowFlags() const;

		float GetAspectRatio() const;

		SDL_Window* GetSDLWindow() const;

	private:
		void CreateSDLWindow();

		void OnResizeWindow(uint32_t p_width, uint32_t p_height);

	private:
		Device& m_device;

		SDL_Window* m_sdlWindow;

		std::string m_title;
		std::pair<uint32_t, uint32_t> m_size;

		float m_aspectRatio;

		bool m_isFullscreen;
		bool m_isActive;

		Settings::ECursorMode m_cursorMode;

		uint32_t m_flags;
	};
}
