#include <algorithm>

#include <glad/glad.h>

#include "OnyxDebug/Assertion.h"
#include "OnyxDebug/Logger.h"
#include "OnyxRendering/RHI/OpenGL/GLTexture.h"
#include "OnyxRendering/OpenGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

namespace
{
	constexpr uint32_t CalculateMipMapLevels(uint32_t p_width, uint32_t p_height)
	{
		uint32_t maxDim = p_width > p_height ? p_width : p_height;

		uint32_t levels = 0;

		while (maxDim > 1)
		{
			//maxDim / 2
			maxDim >>= 1;
			++levels;
		}

		return levels ? levels + 1 : 1u;
	}

	constexpr bool IsValidMipMapFilter(OnyxRendering::Settings::ETextureFilteringMode p_mode)
	{
		return
			p_mode == OnyxRendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_NEAREST ||
			p_mode == OnyxRendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_LINEAR ||
			p_mode == OnyxRendering::Settings::ETextureFilteringMode::LINEAR_MIPMAP_NEAREST ||
			p_mode == OnyxRendering::Settings::ETextureFilteringMode::LINEAR_MIPMAP_LINEAR;
	}
}

template<>
OnyxRendering::RHI::GLTexture::TTexture(OnyxRendering::Settings::ETextureType p_type, std::string_view p_debugName) : TTextureHandle<EBackendType::OpenGL, GLTextureHandleContext>(p_type), m_textureContext{ .Descriptor = {}, .IsAllocated = false, .DebugName = std::string(p_debugName) }
{
	glCreateTextures(m_context.Type, 1, &m_context.ID);
	CreationEvent.Invoke(*this);
}

template<>
OnyxRendering::RHI::GLTexture::~TTexture()
{
	DestructionEvent.Invoke(*this);

	if (m_context.ID != 0)
	{
		glDeleteTextures(1, &m_context.ID);
	}
}

template<>
void OnyxRendering::RHI::GLTexture::Allocate(const OnyxRendering::Settings::TextureDescriptor& p_desc)
{
	auto& desc = m_textureContext.Descriptor;

	desc = p_desc;
	desc.Width = std::max(1u, desc.Width);
	desc.Height = std::max(1u, desc.Height);

	const GLenum target = m_context.Type;
	const GLuint id = m_context.ID;
	const GLenum internalFormat = GetEnumValue<GLenum>(desc.InternalFormat);

	if (desc.UseMutableStorage)
	{
		const auto& mutableDesc = desc.MutableDescriptor;

		ONYX_ASSERT(target == GL_TEXTURE_2D, "Mutable textures are only supported for 2D textures");

		// No DSA version for glTexImage2D (mutable texture),
		// so we need to bind/unbind the texture.
		glBindTexture(target, id);
		glTexImage2D(
			target,
			0,
			static_cast<GLint>(internalFormat),
			static_cast<GLsizei>(desc.Width),
			static_cast<GLsizei>(desc.Height),
			0,
			GetEnumValue<GLenum>(mutableDesc.Format),
			GetEnumValue<GLenum>(mutableDesc.Type),
			mutableDesc.Data
		);
		glBindTexture(target, 0);
	}
	else
	{
		glTextureStorage2D(
			id,
			desc.GenerateMipmaps ? static_cast<GLsizei>(CalculateMipMapLevels(desc.Width, desc.Height)) : 1,
			internalFormat,
			static_cast<GLsizei>(desc.Width),
			static_cast<GLsizei>(desc.Height)
		);
	}

	// Once the texture is allocated, we don't need to set the parameters again
	if (!m_textureContext.IsAllocated)
	{
		glTextureParameteri(id, GL_TEXTURE_MIN_FILTER, static_cast<GLint>(GetEnumValue<GLenum>(p_desc.MinFilter)));
		glTextureParameteri(id, GL_TEXTURE_MAG_FILTER, static_cast<GLint>(GetEnumValue<GLenum>(p_desc.MagFilter)));
		glTextureParameteri(id, GL_TEXTURE_WRAP_S, static_cast<GLint>(GetEnumValue<GLenum>(p_desc.WrapS)));
		glTextureParameteri(id, GL_TEXTURE_WRAP_T, static_cast<GLint>(GetEnumValue<GLenum>(p_desc.WrapT)));
	}

	m_textureContext.IsAllocated = true;
}

template<>
bool OnyxRendering::RHI::GLTexture::IsValid() const
{
	return m_textureContext.IsAllocated;
}

template<>
bool OnyxRendering::RHI::GLTexture::IsMutable() const
{
	return m_textureContext.Descriptor.UseMutableStorage;
}

template<>
void OnyxRendering::RHI::GLTexture::Upload(const void* p_data, OnyxRendering::Settings::EPixelFormat p_format, OnyxRendering::Settings::EPixelType p_type)
{
	ONYX_ASSERT(IsValid(), "Cannot upload data to a texture before it has been allocated");
	ONYX_ASSERT(p_data != nullptr, "Cannot upload texture data from a null pointer");

	if (IsMutable())
	{
		m_textureContext.Descriptor.MutableDescriptor.Data = p_data;
		Allocate(m_textureContext.Descriptor);
	}
	else
	{
		if (m_context.Type == GL_TEXTURE_CUBE_MAP)
		{
			for (uint32_t i = 0; i < 6; ++i)
			{
				glTextureSubImage3D(
					m_context.ID,
					0,
					0,
					0,
					static_cast<GLint>(i),
					static_cast<GLsizei>(m_textureContext.Descriptor.Width),
					static_cast<GLsizei>(m_textureContext.Descriptor.Height),
					1,
					GetEnumValue<GLenum>(p_format),
					GetEnumValue<GLenum>(p_type),
					p_data
				);
			}
		}
		else
		{
			glTextureSubImage2D(
				m_context.ID,
				0,
				0,
				0,
				static_cast<GLsizei>(m_textureContext.Descriptor.Width),
				static_cast<GLsizei>(m_textureContext.Descriptor.Height),
				GetEnumValue<GLenum>(p_format),
				GetEnumValue<GLenum>(p_type),
				p_data
			);
		}
	}
}

template<>
void OnyxRendering::RHI::GLTexture::UploadFace(uint32_t p_faceIndex, const void* p_data, OnyxRendering::Settings::EPixelFormat p_format, OnyxRendering::Settings::EPixelType p_type)
{
	ONYX_ASSERT(IsValid(), "Cannot upload data to a texture before it has been allocated");
	ONYX_ASSERT(p_data != nullptr, "Cannot upload texture data from a null pointer");

	glTextureSubImage3D(
		m_context.ID,
		0,
		0,
		0,
		static_cast<GLint>(p_faceIndex),
		static_cast<GLsizei>(m_textureContext.Descriptor.Width),
		static_cast<GLsizei>(m_textureContext.Descriptor.Height),
		1,
		GetEnumValue<GLenum>(p_format),
		GetEnumValue<GLenum>(p_type),
		p_data
	);
}

template<>
void OnyxRendering::RHI::GLTexture::Resize(uint32_t p_width, uint32_t p_height)
{
	ONYX_ASSERT(IsValid(), "Cannot resize a texture before it has been allocated");
	ONYX_ASSERT(IsMutable(), "Cannot resize an immutable texture");
	m_textureContext.Descriptor.Width = p_width;
	m_textureContext.Descriptor.Height = p_height;

	const GLenum target = m_context.Type;
	const GLenum internalFormat = GetEnumValue<GLenum>(m_textureContext.Descriptor.InternalFormat);
	const auto& mutableDesc = m_textureContext.Descriptor.MutableDescriptor;
	const GLenum uploadFormat = GetEnumValue<GLenum>(mutableDesc.Format);
	const GLenum uploadType = GetEnumValue<GLenum>(mutableDesc.Type);

	glBindTexture(target, m_context.ID);
	glTexImage2D(
		target,
		0,
		static_cast<GLint>(internalFormat),
		static_cast<GLsizei>(p_width),
		static_cast<GLsizei>(p_height),
		0,
		uploadFormat,
		uploadType,
		nullptr
	);
	glBindTexture(target, 0);
}

template<>
const OnyxRendering::Settings::TextureDescriptor& OnyxRendering::RHI::GLTexture::GetDesc() const
{
	ONYX_ASSERT(IsValid(), "Cannot get the descriptor of a texture before it has been allocated");

	return m_textureContext.Descriptor;
}

template<>
void OnyxRendering::RHI::GLTexture::GenerateMipmaps() const
{
	ONYX_ASSERT(IsValid(), "Cannot generate mipmaps for a texture before it has been allocated");
	ONYX_ASSERT(m_textureContext.Descriptor.GenerateMipmaps, "Cannot generate mipmaps for a texture that doesn't use them");

	if (IsValidMipMapFilter(m_textureContext.Descriptor.MinFilter))
	{
		glGenerateTextureMipmap(m_context.ID);
	}
	else
	{
		ONYX_LOG_ERROR("Cannot generate mipmaps for a texture that doesn't use a valid mipmap filter");
	}
}

template<>
void OnyxRendering::RHI::GLTexture::SetBorderColor(const glm::vec4& p_color)
{
	ONYX_ASSERT(IsValid(), "Cannot set border color on a texture before it has been allocated");
	glTextureParameterfv(m_context.ID, GL_TEXTURE_BORDER_COLOR, &p_color.x);
}

template<>
const std::string& OnyxRendering::RHI::GLTexture::GetDebugName() const
{
	return m_textureContext.DebugName;
}
