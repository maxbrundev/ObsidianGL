#include "OnyxEngine/Resources/Mesh.h"

OnyxEngine::Resources::Mesh::Mesh(const std::vector<Geometry::Vertex>& p_vertices, const std::vector<uint32_t>& p_indices, uint32_t p_materialIndex)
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
}

OnyxEngine::Resources::Mesh::~Mesh() = default;

void OnyxEngine::Resources::Mesh::Bind() const
{
	m_vertexArray.Bind();
}

void OnyxEngine::Resources::Mesh::Unbind() const
{
	m_vertexArray.Unbind();
}
