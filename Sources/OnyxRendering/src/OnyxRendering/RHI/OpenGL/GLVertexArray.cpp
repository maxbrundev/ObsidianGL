#include <glad/glad.h>

#include "OnyxDebug/Assertion.h"
#include "OnyxRendering/RHI/OpenGL/GLVertexArray.h"
#include "OnyxRendering/OpenGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

namespace
{
	uint32_t GetDataTypeSizeInBytes(OnyxRendering::Settings::EDataType p_type)
	{
		switch (p_type)
		{
		case OnyxRendering::Settings::EDataType::BYTE: return sizeof(GLbyte);
		case OnyxRendering::Settings::EDataType::UNSIGNED_BYTE: return sizeof(GLubyte);
		case OnyxRendering::Settings::EDataType::SHORT: return sizeof(GLshort);
		case OnyxRendering::Settings::EDataType::UNSIGNED_SHORT: return sizeof(GLushort);
		case OnyxRendering::Settings::EDataType::INT: return sizeof(GLint);
		case OnyxRendering::Settings::EDataType::UNSIGNED_INT: return sizeof(GLuint);
		case OnyxRendering::Settings::EDataType::FLOAT: return sizeof(GLfloat);
		case OnyxRendering::Settings::EDataType::DOUBLE: return sizeof(GLdouble);
		default: return 0;
		}
	}

	uint32_t CalculateTotalVertexSize(OnyxRendering::Settings::VertexAttributeLayout p_attributes)
	{
		uint32_t result = 0;

		for (const auto& attribute : p_attributes)
		{
			result += GetDataTypeSizeInBytes(attribute.Type) * attribute.Count;
		}

		return result;
	}
}

template<>
OnyxRendering::RHI::GLVertexArray::TVertexArray() : m_context{}
{
	glCreateVertexArrays(1, &m_context.ID);
}

template<>
OnyxRendering::RHI::GLVertexArray::~TVertexArray()
{
	if (m_context.ID != 0)
	{
		glDeleteVertexArrays(1, &m_context.ID);
	}
}

template<>
bool OnyxRendering::RHI::GLVertexArray::IsValid() const
{
	return m_context.AttributeCount > 0;
}

template<>
void OnyxRendering::RHI::GLVertexArray::SetLayout(OnyxRendering::Settings::VertexAttributeLayout p_attributes, VertexBuffer& p_vertexBuffer, IndexBuffer& p_indexBuffer)
{
	ONYX_ASSERT(m_context.ID != 0, "Cannot set layout on an invalid vertex array");

	const GLsizei stride = static_cast<GLsizei>(CalculateTotalVertexSize(p_attributes));
	constexpr GLuint bindingIndex = 0;

	glVertexArrayVertexBuffer(m_context.ID, bindingIndex, p_vertexBuffer.GetID(), 0, stride);
	glVertexArrayElementBuffer(m_context.ID, p_indexBuffer.GetID());

	uint32_t relativeOffset = 0;
	GLuint attributeIndex = 0;

	for (const auto& attribute : p_attributes)
	{
		glEnableVertexArrayAttrib(m_context.ID, attributeIndex);

		const bool isIntegerType = attribute.Type != OnyxRendering::Settings::EDataType::FLOAT && attribute.Type != OnyxRendering::Settings::EDataType::DOUBLE;

		if (isIntegerType && !attribute.IsNormalized)
		{
			glVertexArrayAttribIFormat(
				m_context.ID,
				attributeIndex,
				attribute.Count,
				GetEnumValue<GLenum>(attribute.Type),
				relativeOffset
			);
		}
		else
		{
			glVertexArrayAttribFormat(
				m_context.ID,
				attributeIndex,
				attribute.Count,
				GetEnumValue<GLenum>(attribute.Type),
				static_cast<GLboolean>(attribute.IsNormalized),
				relativeOffset
			);
		}

		glVertexArrayAttribBinding(m_context.ID, attributeIndex, bindingIndex);

		relativeOffset += GetDataTypeSizeInBytes(attribute.Type) * attribute.Count;
		++attributeIndex;
	}

	m_context.AttributeCount = static_cast<uint32_t>(p_attributes.size());
}

template<>
void OnyxRendering::RHI::GLVertexArray::ResetLayout()
{
	for (uint32_t i = 0; i < m_context.AttributeCount; ++i)
	{
		glDisableVertexArrayAttrib(m_context.ID, i);
	}

	m_context.AttributeCount = 0;
}

template<>
void OnyxRendering::RHI::GLVertexArray::Bind() const
{
	glBindVertexArray(m_context.ID);
}

template<>
void OnyxRendering::RHI::GLVertexArray::Unbind() const
{
	glBindVertexArray(0);
}

template<>
uint32_t OnyxRendering::RHI::GLVertexArray::GetID() const
{
	return m_context.ID;
}
