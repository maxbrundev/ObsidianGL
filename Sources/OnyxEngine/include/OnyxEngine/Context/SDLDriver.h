#pragma once

#include <SDL3/SDL_render.h>

#include "OnyxEngine/Context/Window.h"

#include "OnyxEngine/Context/Settings/SDLDriverSettings.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Context
{
	class ONYXENGINE_API SDLDriver
	{
	public:
		SDLDriver(Window& p_window, const Settings::SDLDriverSettings& p_driverSettings);
		~SDLDriver();

		void RenderClear() const;
		void RenderCopy(SDL_Texture* p_texture) const;
		void RenderPresent() const;

		SDL_Texture* CreateTexture(SDL_PixelFormat format, SDL_TextureAccess access, int width, int height) const;
		void DestroyTexture(SDL_Texture* p_sdlTexture);

		bool IsActive() const;

		SDL_Renderer* GetRenderer() const;

	private:
		void CreateRenderer(const Settings::SDLDriverSettings& p_driverSettings);

	private:
		Window& m_window;

		SDL_Renderer* m_sdlRenderer;

		bool m_isActive;
	};
}
