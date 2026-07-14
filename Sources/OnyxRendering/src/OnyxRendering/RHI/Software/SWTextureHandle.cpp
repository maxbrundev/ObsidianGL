#include "OnyxRendering/RHI/Software/SWTextureHandle.h"
#include "OnyxRendering/RHI/Software/SWBackend.h"
#include "OnyxRendering/ObsidianGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::SWTextureHandle::TTextureHandle(OnyxRendering::Settings::ETextureType p_type)
	: m_context{ .PoolID = 0, .Type = p_type }
{
}

template<>
OnyxRendering::RHI::SWTextureHandle::TTextureHandle(OnyxRendering::Settings::ETextureType p_type, uint32_t p_id) : 
m_context{ .PoolID = p_id, .Type = p_type }
{
}

template<>
void OnyxRendering::RHI::SWTextureHandle::Bind(uint32_t p_slot) const
{
	if (auto* context = GetActiveSWContext())
	{
		context->BoundTextures[p_slot] = m_context.PoolID;
	}
}

template<>
void OnyxRendering::RHI::SWTextureHandle::Unbind() const
{
	if (auto* context = GetActiveSWContext())
	{
		context->BoundTextures[0] = 0;
	}
}

template<>
uint32_t OnyxRendering::RHI::SWTextureHandle::GetID() const
{
	return m_context.PoolID;
}

template<>
OnyxRendering::Settings::ETextureType OnyxRendering::RHI::SWTextureHandle::GetType() const
{
	return m_context.Type;
}
