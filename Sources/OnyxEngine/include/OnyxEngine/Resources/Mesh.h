#pragma once

#include <vector>

#include "OnyxEngine/Geometry/Vertex.h"
#include "OnyxEngine/Resources/IMesh.h"
#include "OnyxEngine/RHI/VertexArray.h"
#include "OnyxEngine/RHI/VertexBuffer.h"
#include "OnyxEngine/RHI/IndexBuffer.h"
#include "OnyxEngine/Rendering/Settings/VertexAttribute.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Resources
{
	class ONYXENGINE_API Mesh final : public IMesh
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
		uint32_t GetMaterialIndex() const { return m_materialIndex; }

	private:
		static constexpr Rendering::Settings::VertexAttribute VertexLayout[] =
		{
			{ Rendering::Settings::EDataType::FLOAT, 3, false },
			{ Rendering::Settings::EDataType::FLOAT, 4, false },
			{ Rendering::Settings::EDataType::FLOAT, 3, false },
			{ Rendering::Settings::EDataType::FLOAT, 2, false }
		};

		RHI::VertexArray m_vertexArray;
		RHI::VertexBuffer m_vertexBuffer;
		RHI::IndexBuffer m_indexBuffer;
		uint32_t m_vertexCount = 0;
		uint32_t m_indexCount = 0;
		uint32_t m_materialIndex = 0;
	};
}
