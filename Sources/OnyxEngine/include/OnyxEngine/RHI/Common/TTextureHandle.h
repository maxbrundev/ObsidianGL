#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/EBackendType.h"
#include "OnyxEngine/Rendering/Settings/ETextureType.h"

namespace OnyxEngine::RHI
{
	template<EBackendType Backend, class Context>
	class TTextureHandle
	{
	public:
		void Bind(uint32_t p_slot = 0) const;
		void Unbind() const;

		uint32_t GetID() const;
		Rendering::Settings::ETextureType GetType() const;

	protected:
		TTextureHandle(Rendering::Settings::ETextureType p_type);
		TTextureHandle(Rendering::Settings::ETextureType p_type, uint32_t p_id);

	protected:
		Context m_context;
	};
}
