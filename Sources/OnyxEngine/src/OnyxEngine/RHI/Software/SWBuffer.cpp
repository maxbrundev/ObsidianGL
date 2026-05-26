#include <ObsidianGL/ObsidianGL.h>

#include "OnyxEngine/RHI/Software/SWBuffer.h"
#include "OnyxEngine/Rendering/ObsidianGLBindings.h"
#include "OnyxEngine/Tools/Utils/Enum.h"

template<>
OnyxEngine::RHI::SWBuffer::TBuffer(Rendering::Settings::EBufferType p_type) : m_bufferContext{ .PoolId = 0, .Type = p_type }
{
	m_bufferContext.PoolId = ObsidianGL::CreateBuffer();
}

template<>
OnyxEngine::RHI::SWBuffer::~TBuffer()
{
	if (m_bufferContext.PoolId != 0)
	{
		ObsidianGL::DeleteBuffer(m_bufferContext.PoolId);
	}
}

template<>
bool OnyxEngine::RHI::SWBuffer::IsValid() const
{
	return m_bufferContext.PoolId != 0 && m_bufferContext.Type != Rendering::Settings::EBufferType::UNKNOWN;
}

template<>
uint64_t OnyxEngine::RHI::SWBuffer::GetSize() const
{
	return m_bufferContext.AllocatedBytes;
}

template<>
bool OnyxEngine::RHI::SWBuffer::IsEmpty() const
{
	return GetSize() == 0;
}

template<>
uint64_t OnyxEngine::RHI::SWBuffer::Allocate(uint64_t p_sizeInBytes, Rendering::Settings::EAccessSpecifier p_usage)
{
	m_bufferContext.AllocatedBytes = p_sizeInBytes;

	return p_sizeInBytes;
}

template<>
void OnyxEngine::RHI::SWBuffer::Upload(const void* p_data)
{
	ObsidianGL::SetBufferData(m_bufferContext.PoolId, p_data, static_cast<uint32_t>(m_bufferContext.AllocatedBytes));
}

template<>
void OnyxEngine::RHI::SWBuffer::Upload(const void* p_data, BufferMemoryRange p_range)
{
	ObsidianGL::SetBufferData(m_bufferContext.PoolId, p_data, static_cast<uint32_t>(p_range.Size));
}

template<>
void OnyxEngine::RHI::SWBuffer::Bind() const
{
}

template<>
void OnyxEngine::RHI::SWBuffer::BindIndexed(uint32_t p_index) const
{
}

template<>
void OnyxEngine::RHI::SWBuffer::Unbind() const
{
}

template<>
uint32_t OnyxEngine::RHI::SWBuffer::GetID() const
{
	return m_bufferContext.PoolId;
}
