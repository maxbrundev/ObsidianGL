#pragma once

#include <vector>

#include "OnyxRendering/Geometry/Vertex.h"
#include "OnyxRendering/Resources/IMesh.h"
#include "OnyxRendering/RHI/VertexArray.h"
#include "OnyxRendering/RHI/VertexBuffer.h"
#include "OnyxRendering/RHI/IndexBuffer.h"
#include "OnyxRendering/Settings/VertexAttribute.h"

namespace OnyxRendering::Resources
{
	class Mesh final : public IMesh
	{
	public:
		Mesh(const std::vector<Geometry::Vertex>& p_vertices, const std::vector<uint32_t>& p_indices, uint32_t p_materialIndex = 0);
		~Mesh() override;

		void Bind() const override;
		void Unbind() const override;

		uint32_t GetVertexCount() const override { return m_vertexCount; }
		uint32_t GetIndexCount() const override { return m_indexCount; }
		uint32_t GetVertexBufferID() const override { return m_vertexBuffer.GetID(); }
		uint32_t GetIndexBufferID() const override { return m_indexBuffer.GetID(); }
		uint32_t GetMaterialIndex() const override { return m_materialIndex; }

		const Geometry::BoundingSphere& GetBoundingSphere() const override;

	private:
		static constexpr OnyxRendering::Settings::VertexAttribute VertexLayout[] =
		{
			{ OnyxRendering::Settings::EDataType::FLOAT, 3, false },
			{ OnyxRendering::Settings::EDataType::FLOAT, 4, false },
			{ OnyxRendering::Settings::EDataType::FLOAT, 3, false },
			{ OnyxRendering::Settings::EDataType::FLOAT, 2, false },
			{ OnyxRendering::Settings::EDataType::FLOAT, 3, false }
		};

		RHI::VertexArray m_vertexArray;
		RHI::VertexBuffer m_vertexBuffer;
		RHI::IndexBuffer m_indexBuffer;
		uint32_t m_vertexCount = 0;
		uint32_t m_indexCount = 0;
		uint32_t m_materialIndex = 0;

		Geometry::BoundingSphere m_boundingSphere;
	};
}
