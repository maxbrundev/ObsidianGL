#include "OnyxEngine/RHI/Software/SWTextureHandle.h"
#include "OnyxEngine/RHI/Software/SWBackend.h"
#include "OnyxEngine/Rendering/ObsidianGLBindings.h"
#include "OnyxEngine/Tools/Utils/Enum.h"

template<>
OnyxEngine::RHI::SWTextureHandle::TTextureHandle(Rendering::Settings::ETextureType p_type)
	: m_context{ .PoolID = 0, .Type = p_type }
{
}

template<>
OnyxEngine::RHI::SWTextureHandle::TTextureHandle(Rendering::Settings::ETextureType p_type, uint32_t p_id) : 
m_context{ .PoolID = p_id, .Type = p_type }
{
}

template<>
void OnyxEngine::RHI::SWTextureHandle::Bind(uint32_t p_slot) const
{
	if (auto* context = GetActiveSWContext())
	{
		context->CommandBuffer.SetTexture(static_cast<uint8_t>(p_slot), m_context.PoolID);
	}
}

template<>
void OnyxEngine::RHI::SWTextureHandle::Unbind() const
{
	if (auto* context = GetActiveSWContext())
	{
		context->CommandBuffer.SetTexture(0, 0);
	}
}

template<>
uint32_t OnyxEngine::RHI::SWTextureHandle::GetID() const
{
	return m_context.PoolID;
}

template<>
OnyxEngine::Rendering::Settings::ETextureType OnyxEngine::RHI::SWTextureHandle::GetType() const
{
	return m_context.Type;
}
