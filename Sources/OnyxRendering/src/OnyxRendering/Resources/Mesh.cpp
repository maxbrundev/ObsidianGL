#include "OnyxRendering/Resources/Mesh.h"

#include <glm/glm.hpp>

namespace
{
	OnyxRendering::Geometry::BoundingSphere ComputeBoundingSphere(const std::vector<OnyxRendering::Geometry::Vertex>& p_vertices)
	{
		OnyxRendering::Geometry::BoundingSphere boundingSphere;

		if (p_vertices.empty())
		{
			return boundingSphere;
		}

		glm::vec3 minBounds = p_vertices[0].Position;
		glm::vec3 maxBounds = p_vertices[0].Position;

		for (const auto& vertex : p_vertices)
		{
			minBounds = glm::min(minBounds, vertex.Position);
			maxBounds = glm::max(maxBounds, vertex.Position);
		}

		boundingSphere.Position = (minBounds + maxBounds) * 0.5f;

		for (const auto& vertex : p_vertices)
		{
			boundingSphere.Radius = glm::max(boundingSphere.Radius, glm::distance(boundingSphere.Position, vertex.Position));
		}

		return boundingSphere;
	}
}

OnyxRendering::Resources::Mesh::Mesh(const std::vector<Geometry::Vertex>& p_vertices, const std::vector<uint32_t>& p_indices, uint32_t p_materialIndex)
	: m_vertexCount(static_cast<uint32_t>(p_vertices.size()))
	, m_indexCount(static_cast<uint32_t>(p_indices.size()))
	, m_materialIndex(p_materialIndex)
{
	m_vertexBuffer.Allocate(p_vertices.size() * sizeof(Geometry::Vertex));
	m_vertexBuffer.Upload(p_vertices.data());

	if (!p_indices.empty())
	{
		m_indexBuffer.Allocate(p_indices.size() * sizeof(uint32_t));
		m_indexBuffer.Upload(p_indices.data());
	}

	m_vertexArray.SetLayout(VertexLayout, m_vertexBuffer, m_indexBuffer);

	m_boundingSphere = ComputeBoundingSphere(p_vertices);
}

OnyxRendering::Resources::Mesh::~Mesh() = default;

void OnyxRendering::Resources::Mesh::Bind() const
{
	m_vertexArray.Bind();
}

void OnyxRendering::Resources::Mesh::Unbind() const
{
	m_vertexArray.Unbind();
}

const OnyxRendering::Geometry::BoundingSphere& OnyxRendering::Resources::Mesh::GetBoundingSphere() const
{
	return m_boundingSphere;
}
