#pragma once

#include <utility>
#include <cstdint>

#include <SDL3/SDL_video.h>

#include "OnyxEngine/Context/IDisplay.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Context
{
	class ONYXENGINE_API OpenGLDisplay : public IDisplay
	{
	public:
		OpenGLDisplay(SDL_Window* p_window, uint16_t p_width, uint16_t p_height);
		~OpenGLDisplay() override;

		void Clear() const override;
		void Compose() const override;
		void Present() const override;
		void Resize(uint16_t p_width, uint16_t p_height) override;
		void UpdateDisplayTexture(const void* p_data, uint32_t p_pitch) const override;
		std::pair<uint16_t, uint16_t> GetSize() const override;
		SDL_Texture* GetTexture() override { return nullptr; }

	private:
		SDL_Window* m_window;
		SDL_GLContext m_glContext;
		std::pair<uint16_t, uint16_t> m_size;
	};
}
