#include <glad/glad.h>

#include "OnyxRendering/RHI/OpenGL/GLTextureHandle.h"
#include "OnyxRendering/OpenGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::GLTextureHandle::TTextureHandle(OnyxRendering::Settings::ETextureType p_type)
	: m_context{ .ID = 0, .Type = GetEnumValue<GLenum>(p_type) }
{
}

template<>
OnyxRendering::RHI::GLTextureHandle::TTextureHandle(OnyxRendering::Settings::ETextureType p_type, uint32_t p_id)
	: m_context{ .ID = p_id, .Type = GetEnumValue<GLenum>(p_type) }
{
}

template<>
void OnyxRendering::RHI::GLTextureHandle::Bind(uint32_t p_slot) const
{
	glBindTextureUnit(static_cast<GLuint>(p_slot), m_context.ID);
}

template<>
void OnyxRendering::RHI::GLTextureHandle::Unbind() const
{
	glBindTexture(m_context.Type, 0);
}

template<>
uint32_t OnyxRendering::RHI::GLTextureHandle::GetID() const
{
	return m_context.ID;
}

template<>
OnyxRendering::Settings::ETextureType OnyxRendering::RHI::GLTextureHandle::GetType() const
{
	return GetValueEnum<OnyxRendering::Settings::ETextureType, GLenum>(m_context.Type);
}
