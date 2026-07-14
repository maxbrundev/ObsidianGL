#pragma once

#include <cstdint>

#include "OnyxRendering/Geometry/BoundingSphere.h"

namespace OnyxRendering::Resources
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

		virtual uint32_t GetMaterialIndex() const { return 0; }

		virtual const Geometry::BoundingSphere& GetBoundingSphere() const
		{
			static const Geometry::BoundingSphere EmptyBoundingSphere;
			return EmptyBoundingSphere;
		}
	};
}
