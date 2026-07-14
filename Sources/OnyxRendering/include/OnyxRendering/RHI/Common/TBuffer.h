#pragma once

#include <cstdint>

#include "OnyxRendering/RHI/EBackendType.h"
#include "OnyxRendering/Settings/EBufferType.h"
#include "OnyxRendering/Settings/EAccessSpecifier.h"

namespace OnyxRendering::RHI
{
	struct BufferMemoryRange
	{
		uint64_t Offset = 0;
		uint64_t Size = 0;
	};

	template<EBackendType Backend, class BufferContext>
	class TBuffer
	{
	public:
		TBuffer(OnyxRendering::Settings::EBufferType p_type);
		~TBuffer();

		uint64_t Allocate(uint64_t p_sizeInBytes, OnyxRendering::Settings::EAccessSpecifier p_usage = OnyxRendering::Settings::EAccessSpecifier::STATIC_DRAW);
		void Upload(const void* p_data);
		void Upload(const void* p_data, BufferMemoryRange p_range);

		void Bind() const;
		void BindIndexed(uint32_t p_index) const;
		void Unbind() const;

		bool IsValid() const;
		bool IsEmpty() const;
		uint64_t GetSize() const;
		uint32_t GetID() const;

	protected:
		BufferContext m_bufferContext;
	};
}
