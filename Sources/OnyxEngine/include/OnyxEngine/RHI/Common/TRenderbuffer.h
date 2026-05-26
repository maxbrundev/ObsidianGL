#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/EBackendType.h"
#include "OnyxEngine/Rendering/Settings/EInternalFormat.h"

namespace OnyxEngine::RHI
{
	template<EBackendType Backend, class Context>
	class TRenderbuffer final
	{
	public:
		TRenderbuffer();
		~TRenderbuffer();

		void Bind() const;
		void Unbind() const;

		uint32_t GetID() const;

		void Allocate(uint16_t p_width, uint16_t p_height, Rendering::Settings::EInternalFormat p_format);
		bool IsValid() const;

		void Resize(uint16_t p_width, uint16_t p_height);

		uint16_t GetWidth() const;
		uint16_t GetHeight() const;

	private:
		Context m_context;
	};
}
