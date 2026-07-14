#pragma once

#include <cstdint>

#include "OnyxRendering/RHI/EBackendType.h"
#include "OnyxRendering/Settings/ETextureType.h"

namespace OnyxRendering::RHI
{
	template<EBackendType Backend, class Context>
	class TTextureHandle
	{
	public:
		void Bind(uint32_t p_slot = 0) const;
		void Unbind() const;

		uint32_t GetID() const;
		OnyxRendering::Settings::ETextureType GetType() const;

	protected:
		TTextureHandle(OnyxRendering::Settings::ETextureType p_type);
		TTextureHandle(OnyxRendering::Settings::ETextureType p_type, uint32_t p_id);

	protected:
		Context m_context;
	};
}
