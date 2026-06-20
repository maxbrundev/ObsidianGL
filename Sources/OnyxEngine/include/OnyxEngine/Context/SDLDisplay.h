#pragma once

#include <cstdint>
#include <utility>

#include "OnyxEngine/Context/IDisplay.h"
#include "OnyxEngine/Context/SDLDriver.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Context
{
	class ONYXENGINE_API SDLDisplay : public IDisplay
	{
	public:
		SDLDisplay(SDLDriver& p_driver, uint16_t p_width, uint16_t p_height);
		~SDLDisplay() override;

		void Clear() const override;
		void Compose() const override;
		void Present() const override;
		void UpdateDisplayTexture(const void* p_data, uint32_t p_pitch) const override;
		void Resize(uint16_t p_width, uint16_t p_height) override;
		std::pair<uint16_t, uint16_t> GetSize() const override;
		SDL_Texture* GetTexture() override { return m_displayTexture; }

	private:
		SDLDriver& m_driver;
		SDL_Texture* m_displayTexture;
		std::pair<uint16_t, uint16_t> m_size;
	};
}
