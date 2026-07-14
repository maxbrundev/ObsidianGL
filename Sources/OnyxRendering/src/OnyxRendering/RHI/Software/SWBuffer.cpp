#include <ObsidianGL/ObsidianGL.h>

#include "OnyxRendering/RHI/Software/SWBuffer.h"
#include "OnyxRendering/ObsidianGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::SWBuffer::TBuffer(OnyxRendering::Settings::EBufferType p_type) : m_bufferContext{ .PoolId = 0, .Type = p_type }
{
	m_bufferContext.PoolId = ObsidianGL::CreateBuffer();
}

template<>
OnyxRendering::RHI::SWBuffer::~TBuffer()
{
	if (m_bufferContext.PoolId != 0)
	{
		ObsidianGL::DeleteBuffer(m_bufferContext.PoolId);
	}
}

template<>
bool OnyxRendering::RHI::SWBuffer::IsValid() const
{
	return m_bufferContext.PoolId != 0 && m_bufferContext.Type != OnyxRendering::Settings::EBufferType::UNKNOWN;
}

template<>
uint64_t OnyxRendering::RHI::SWBuffer::GetSize() const
{
	return m_bufferContext.AllocatedBytes;
}

template<>
bool OnyxRendering::RHI::SWBuffer::IsEmpty() const
{
	return GetSize() == 0;
}

template<>
uint64_t OnyxRendering::RHI::SWBuffer::Allocate(uint64_t p_sizeInBytes, OnyxRendering::Settings::EAccessSpecifier p_usage)
{
	m_bufferContext.AllocatedBytes = p_sizeInBytes;

	return p_sizeInBytes;
}

template<>
void OnyxRendering::RHI::SWBuffer::Upload(const void* p_data)
{
	ObsidianGL::SetBufferData(m_bufferContext.PoolId, p_data, static_cast<uint32_t>(m_bufferContext.AllocatedBytes));
}

template<>
void OnyxRendering::RHI::SWBuffer::Upload(const void* p_data, BufferMemoryRange p_range)
{
	ObsidianGL::SetBufferData(m_bufferContext.PoolId, p_data, static_cast<uint32_t>(p_range.Size));
}

template<>
void OnyxRendering::RHI::SWBuffer::Bind() const
{
}

template<>
void OnyxRendering::RHI::SWBuffer::BindIndexed(uint32_t p_index) const
{
	if (m_bufferContext.Type == OnyxRendering::Settings::EBufferType::SHADER_STORAGE)
	{
		ObsidianGL::BindShaderStorageBufferBase(p_index, m_bufferContext.PoolId);
	}
	else
	{
		ObsidianGL::BindUniformBufferBase(p_index, m_bufferContext.PoolId);
	}
}

template<>
void OnyxRendering::RHI::SWBuffer::Unbind() const
{
}

template<>
uint32_t OnyxRendering::RHI::SWBuffer::GetID() const
{
	return m_bufferContext.PoolId;
}
