#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/EBackendType.h"
#include "OnyxEngine/Rendering/Settings/EBufferType.h"
#include "OnyxEngine/Rendering/Settings/EAccessSpecifier.h"

namespace OnyxEngine::RHI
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
		TBuffer(Rendering::Settings::EBufferType p_type);
		~TBuffer();

		uint64_t Allocate(uint64_t p_sizeInBytes, Rendering::Settings::EAccessSpecifier p_usage = Rendering::Settings::EAccessSpecifier::STATIC_DRAW);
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
