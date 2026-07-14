#include <glad/glad.h>

#include "OnyxDebug/Assertion.h"
#include "OnyxRendering/RHI/OpenGL/GLBuffer.h"
#include "OnyxRendering/OpenGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::GLBuffer::TBuffer(OnyxRendering::Settings::EBufferType p_type) : m_bufferContext{ .Type = p_type }
{
	glCreateBuffers(1, &m_bufferContext.ID);
}

template<>
OnyxRendering::RHI::GLBuffer::~TBuffer()
{
	if (m_bufferContext.ID != 0)
	{
		glDeleteBuffers(1, &m_bufferContext.ID);
	}
}

template<>
bool OnyxRendering::RHI::GLBuffer::IsValid() const
{
	return m_bufferContext.ID != 0 && m_bufferContext.Type != OnyxRendering::Settings::EBufferType::UNKNOWN;
}

template<>
uint64_t OnyxRendering::RHI::GLBuffer::GetSize() const
{
	ONYX_ASSERT(IsValid(), "Cannot get size of an invalid buffer");

	return m_bufferContext.AllocatedBytes;
}

template<>
bool OnyxRendering::RHI::GLBuffer::IsEmpty() const
{
	return GetSize() == 0;
}

template<>
uint64_t OnyxRendering::RHI::GLBuffer::Allocate(uint64_t p_sizeInBytes, OnyxRendering::Settings::EAccessSpecifier p_usage)
{
	ONYX_ASSERT(IsValid(), "Cannot allocate memory for an invalid buffer");
	glNamedBufferData(m_bufferContext.ID, static_cast<GLsizeiptr>(p_sizeInBytes), nullptr, GetEnumValue<GLenum>(p_usage));
	m_bufferContext.AllocatedBytes = p_sizeInBytes;

	return p_sizeInBytes;
}

template<>
void OnyxRendering::RHI::GLBuffer::Upload(const void* p_data)
{
	ONYX_ASSERT(IsValid(), "Cannot upload data to an invalid buffer");
	ONYX_ASSERT(!IsEmpty(), "Cannot upload data to an empty buffer");
	glNamedBufferSubData(m_bufferContext.ID, 0, static_cast<GLsizeiptr>(m_bufferContext.AllocatedBytes), p_data);
}

template<>
void OnyxRendering::RHI::GLBuffer::Upload(const void* p_data, BufferMemoryRange p_range)
{
	ONYX_ASSERT(IsValid(), "Cannot upload data to an invalid buffer");
	ONYX_ASSERT(!IsEmpty(), "Cannot upload data to an empty buffer");
	glNamedBufferSubData(
		m_bufferContext.ID,
		static_cast<GLintptr>(p_range.Offset),
		static_cast<GLsizeiptr>(p_range.Size),
		p_data
	);
}

template<>
void OnyxRendering::RHI::GLBuffer::Bind() const
{
	ONYX_ASSERT(IsValid(), "Cannot bind an invalid buffer");
	glBindBuffer(GetEnumValue<GLenum>(m_bufferContext.Type), m_bufferContext.ID);
}

template<>
void OnyxRendering::RHI::GLBuffer::BindIndexed(uint32_t p_index) const
{
	ONYX_ASSERT(IsValid(), "Cannot bind an invalid buffer");
	glBindBufferBase(GetEnumValue<GLenum>(m_bufferContext.Type), p_index, m_bufferContext.ID);
}

template<>
void OnyxRendering::RHI::GLBuffer::Unbind() const
{
	glBindBuffer(GetEnumValue<GLenum>(m_bufferContext.Type), 0);
}

template<>
uint32_t OnyxRendering::RHI::GLBuffer::GetID() const
{
	ONYX_ASSERT(IsValid(), "Cannot get ID of an invalid buffer");

	return m_bufferContext.ID;
}
