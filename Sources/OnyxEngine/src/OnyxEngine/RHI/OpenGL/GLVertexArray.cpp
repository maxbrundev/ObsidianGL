#include <glad/glad.h>

#include "OnyxEngine/Debug/Assertion.h"
#include "OnyxEngine/RHI/OpenGL/GLVertexArray.h"
#include "OnyxEngine/Rendering/OpenGLBindings.h"
#include "OnyxEngine/Tools/Utils/Enum.h"

namespace
{
	uint32_t GetDataTypeSizeInBytes(OnyxEngine::Rendering::Settings::EDataType p_type)
	{
		switch (p_type)
		{
		case OnyxEngine::Rendering::Settings::EDataType::BYTE: return sizeof(GLbyte);
		case OnyxEngine::Rendering::Settings::EDataType::UNSIGNED_BYTE: return sizeof(GLubyte);
		case OnyxEngine::Rendering::Settings::EDataType::SHORT: return sizeof(GLshort);
		case OnyxEngine::Rendering::Settings::EDataType::UNSIGNED_SHORT: return sizeof(GLushort);
		case OnyxEngine::Rendering::Settings::EDataType::INT: return sizeof(GLint);
		case OnyxEngine::Rendering::Settings::EDataType::UNSIGNED_INT: return sizeof(GLuint);
		case OnyxEngine::Rendering::Settings::EDataType::FLOAT: return sizeof(GLfloat);
		case OnyxEngine::Rendering::Settings::EDataType::DOUBLE: return sizeof(GLdouble);
		default: return 0;
		}
	}

	uint32_t CalculateTotalVertexSize(OnyxEngine::Rendering::Settings::VertexAttributeLayout p_attributes)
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
OnyxEngine::RHI::GLVertexArray::TVertexArray() : m_context{}
{
	glCreateVertexArrays(1, &m_context.ID);
}

template<>
OnyxEngine::RHI::GLVertexArray::~TVertexArray()
{
	if (m_context.ID != 0)
	{
		glDeleteVertexArrays(1, &m_context.ID);
	}
}

template<>
bool OnyxEngine::RHI::GLVertexArray::IsValid() const
{
	return m_context.AttributeCount > 0;
}

template<>
void OnyxEngine::RHI::GLVertexArray::SetLayout(Rendering::Settings::VertexAttributeLayout p_attributes, VertexBuffer& p_vertexBuffer, IndexBuffer& p_indexBuffer)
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

		const bool isIntegerType = attribute.Type != Rendering::Settings::EDataType::FLOAT && attribute.Type != Rendering::Settings::EDataType::DOUBLE;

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
void OnyxEngine::RHI::GLVertexArray::ResetLayout()
{
	for (uint32_t i = 0; i < m_context.AttributeCount; ++i)
	{
		glDisableVertexArrayAttrib(m_context.ID, i);
	}

	m_context.AttributeCount = 0;
}

template<>
void OnyxEngine::RHI::GLVertexArray::Bind() const
{
	glBindVertexArray(m_context.ID);
}

template<>
void OnyxEngine::RHI::GLVertexArray::Unbind() const
{
	glBindVertexArray(0);
}

template<>
uint32_t OnyxEngine::RHI::GLVertexArray::GetID() const
{
	return m_context.ID;
}
