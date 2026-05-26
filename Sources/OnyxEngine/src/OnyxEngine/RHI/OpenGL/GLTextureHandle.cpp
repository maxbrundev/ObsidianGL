#include <glad/glad.h>

#include "OnyxEngine/RHI/OpenGL/GLTextureHandle.h"
#include "OnyxEngine/Rendering/OpenGLBindings.h"
#include "OnyxEngine/Tools/Utils/Enum.h"

template<>
OnyxEngine::RHI::GLTextureHandle::TTextureHandle(Rendering::Settings::ETextureType p_type)
	: m_context{ .ID = 0, .Type = GetEnumValue<GLenum>(p_type) }
{
}

template<>
OnyxEngine::RHI::GLTextureHandle::TTextureHandle(Rendering::Settings::ETextureType p_type, uint32_t p_id)
	: m_context{ .ID = p_id, .Type = GetEnumValue<GLenum>(p_type) }
{
}

template<>
void OnyxEngine::RHI::GLTextureHandle::Bind(uint32_t p_slot) const
{
	glBindTextureUnit(static_cast<GLuint>(p_slot), m_context.ID);
}

template<>
void OnyxEngine::RHI::GLTextureHandle::Unbind() const
{
	glBindTexture(m_context.Type, 0);
}

template<>
uint32_t OnyxEngine::RHI::GLTextureHandle::GetID() const
{
	return m_context.ID;
}

template<>
OnyxEngine::Rendering::Settings::ETextureType OnyxEngine::RHI::GLTextureHandle::GetType() const
{
	return GetValueEnum<Rendering::Settings::ETextureType, GLenum>(m_context.Type);
}
