#pragma once

#include <cstdint>

#include "OnyxRendering/RHI/EBackendType.h"
#include "OnyxRendering/Settings/EInternalFormat.h"

namespace OnyxRendering::RHI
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

		void Allocate(uint16_t p_width, uint16_t p_height, OnyxRendering::Settings::EInternalFormat p_format);
		bool IsValid() const;

		void Resize(uint16_t p_width, uint16_t p_height);

		uint16_t GetWidth() const;
		uint16_t GetHeight() const;

	private:
		Context m_context;
	};
}
