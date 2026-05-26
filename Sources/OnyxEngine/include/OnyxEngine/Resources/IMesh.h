#pragma once

#include <cstdint>

namespace OnyxEngine::Resources
{
	class IMesh
	{
	public:
		IMesh() = default;
		virtual ~IMesh() = default;

		virtual void Bind() const = 0;
		virtual void Unbind() const = 0;

		virtual uint32_t GetVertexCount() const = 0;
		virtual uint32_t GetIndexCount() const = 0;

		virtual uint32_t GetVertexBufferID() const = 0;
		virtual uint32_t GetIndexBufferID() const = 0;
	};
}
