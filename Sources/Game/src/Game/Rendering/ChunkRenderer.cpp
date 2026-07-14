#include "Game/Rendering/ChunkRenderer.h"

#include <OnyxDebug/Logger.h>
#include <OnyxRendering/RHI/EBackendType.h>
#include <OnyxRendering/RHI/IndexBuffer.h>
#include <OnyxRendering/RHI/VertexArray.h>
#include <OnyxRendering/RHI/VertexBuffer.h>
#include <OnyxRendering/Settings/EAccessSpecifier.h>
#include <OnyxRendering/Settings/EPrimitiveMode.h>
#include <OnyxRendering/Settings/VertexAttribute.h>
#include <OnyxRendering/Resources/Shader.inl>

#include <OnyxCore/Global/ServiceLocator.h>
#include <OnyxCore/Managers/ShaderManager.h>
#include <OnyxCore/Managers/TextureManager.h>

#include "Game/Core/World/Settings/WorldSettings.h"
#include "Game/Resources/Shaders/TerrainShader.h"

static constexpr OnyxRendering::Settings::VertexAttribute ChunkVertexLayout[] =
{
	{ OnyxRendering::Settings::EDataType::FLOAT, 3, false },
	{ OnyxRendering::Settings::EDataType::FLOAT, 4, false },
	{ OnyxRendering::Settings::EDataType::FLOAT, 3, false },
	{ OnyxRendering::Settings::EDataType::FLOAT, 2, false },
	{ OnyxRendering::Settings::EDataType::FLOAT, 3, false }
};

void Game::Rendering::ChunkRenderer::Initialize(OnyxRendering::Driver& p_driver)
{
	if constexpr (OnyxRendering::Driver::GetBackend() == OnyxRendering::RHI::EBackendType::OpenGL)
	{
		m_terrainShader = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::ShaderManager>().LoadResource("Shaders/Terrain.glsl");

		if (!m_terrainShader)
		{
			ONYX_LOG_ERROR("ChunkRenderer: failed to compile terrain GLSL shader");
		}
	}
	else
	{
		m_terrainShader = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::ShaderManager>().CreateShader<Game::Resources::Shaders::TerrainShader>("Terrain");
	}

	m_atlasTexture = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::TextureManager>().LoadTexture(
		"Textures/terrain.png",
		OnyxRendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_LINEAR,
		OnyxRendering::Settings::ETextureFilteringMode::NEAREST,
		OnyxRendering::Settings::EWrapMode::CLAMP_TO_EDGE,
		OnyxRendering::Settings::EWrapMode::CLAMP_TO_EDGE,
		false,
		true
	);

	if (!m_atlasTexture)
	{
		ONYX_LOG_ERROR("ChunkRenderer: failed to load terrain.png");
	}
}

void Game::Rendering::ChunkRenderer::Shutdown()
{
}

void Game::Rendering::ChunkRenderer::UploadChunkMesh(Game::Core::Chunks::Chunk& p_chunk, const Game::Core::Mesh::ChunkMeshData& p_meshData)
{
	UploadBatch(p_chunk.OpaqueBatch, p_meshData.OpaqueVertices);
	UploadBatch(p_chunk.WaterBatch, p_meshData.WaterVertices);
}

void Game::Rendering::ChunkRenderer::DrawOpaque(OnyxRendering::Data::PipelineState p_pipelineState, const std::unordered_map<Game::Core::Chunks::ChunkKey, Game::Core::Chunks::Chunk*, Game::Core::Chunks::ChunkKeyHash>& p_chunks, int p_playerCX, int p_playerCZ, int p_renderDistance, const OnyxRendering::Data::Frustum& p_frustum, OnyxRendering::Driver& p_driver)
{
	m_atlasTexture->GetTexture().Bind(0);

	if (m_terrainShader)
	{
		m_terrainShader->SetUniformInt("uDiffuse", 0);
	}

	for (int dx = -p_renderDistance; dx <= p_renderDistance; ++dx)
	{
		for (int dz = -p_renderDistance; dz <= p_renderDistance; ++dz)
		{
			const Game::Core::Chunks::ChunkKey key = { p_playerCX + dx, p_playerCZ + dz };

			auto it = p_chunks.find(key);

			if (it == p_chunks.end())
			{
				continue;
			}

			const glm::vec3 aabbMin(
				static_cast<float>(key.first * Game::Core::World::Settings::CHUNK_SIZE),
				0.0f,
				static_cast<float>(key.second * Game::Core::World::Settings::CHUNK_SIZE)
			);
			const glm::vec3 aabbMax(
				static_cast<float>((key.first + 1) * Game::Core::World::Settings::CHUNK_SIZE),
				static_cast<float>(Game::Core::World::Settings::CHUNK_HEIGHT),
				static_cast<float>((key.second + 1) * Game::Core::World::Settings::CHUNK_SIZE)
			);

			if (!p_frustum.AABBInFrustum(aabbMin, aabbMax))
			{
				continue;
			}

			const Game::Core::Chunks::Chunk* chunk = it->second;

			if (!chunk->MeshReady || !chunk->OpaqueBatch.IsReady())
			{
				continue;
			}

			p_driver.Draw(p_pipelineState, chunk->OpaqueBatch, OnyxRendering::Settings::EPrimitiveMode::TRIANGLES);
		}
	}
}

void Game::Rendering::ChunkRenderer::DrawWater(OnyxRendering::Data::PipelineState p_pipelineState, const std::unordered_map<Game::Core::Chunks::ChunkKey, Game::Core::Chunks::Chunk*, Game::Core::Chunks::ChunkKeyHash>& p_chunks, int p_playerCX, int p_playerCZ, int p_renderDistance, const OnyxRendering::Data::Frustum& p_frustum, OnyxRendering::Driver& p_driver)
{
	m_atlasTexture->GetTexture().Bind(0);

	if (m_terrainShader)
	{
		m_terrainShader->SetUniformInt("uDiffuse", 0);
	}

	for (int dx = -p_renderDistance; dx <= p_renderDistance; ++dx)
	{
		for (int dz = -p_renderDistance; dz <= p_renderDistance; ++dz)
		{
			const Game::Core::Chunks::ChunkKey key = { p_playerCX + dx, p_playerCZ + dz };

			auto it = p_chunks.find(key);

			if (it == p_chunks.end())
			{
				continue;
			}

			const glm::vec3 aabbMin(
				static_cast<float>(key.first * Game::Core::World::Settings::CHUNK_SIZE),
				0.0f,
				static_cast<float>(key.second * Game::Core::World::Settings::CHUNK_SIZE)
			);
			const glm::vec3 aabbMax(
				static_cast<float>((key.first + 1) * Game::Core::World::Settings::CHUNK_SIZE),
				static_cast<float>(Game::Core::World::Settings::CHUNK_HEIGHT),
				static_cast<float>((key.second + 1) * Game::Core::World::Settings::CHUNK_SIZE)
			);

			if (!p_frustum.AABBInFrustum(aabbMin, aabbMax))
			{
				continue;
			}

			const Game::Core::Chunks::Chunk* chunk = it->second;

			if (!chunk->MeshReady || !chunk->WaterBatch.IsReady())
			{
				continue;
			}

			p_driver.Draw(p_pipelineState, chunk->WaterBatch, OnyxRendering::Settings::EPrimitiveMode::TRIANGLES);
		}
	}
}

void Game::Rendering::ChunkRenderer::UploadBatch(Game::Core::Chunks::ChunkDrawBatch& p_batch, const std::vector<OnyxRendering::Geometry::Vertex>& p_verts)
{
	if (p_verts.empty())
	{
		p_batch.Reset();
		p_batch.VertexCount = 0;
		p_batch.IndexCount = 0;

		return;
	}

	const uint64_t vertexBytes = p_verts.size() * sizeof(OnyxRendering::Geometry::Vertex);
	const uint32_t quadCount = static_cast<uint32_t>(p_verts.size()) / 4;
	const uint32_t indexCount = quadCount * 6;
	const uint64_t indexBytes = indexCount * sizeof(uint32_t);

	p_batch.VertexBuffer = std::make_unique<OnyxRendering::RHI::VertexBuffer>();
	p_batch.IndexBuffer = std::make_unique<OnyxRendering::RHI::IndexBuffer>();
	p_batch.VertexArray = std::make_unique<OnyxRendering::RHI::VertexArray>();

	p_batch.VertexBuffer->Allocate(vertexBytes, OnyxRendering::Settings::EAccessSpecifier::STATIC_DRAW);
	p_batch.VertexBuffer->Upload(p_verts.data(), OnyxRendering::RHI::BufferMemoryRange{ 0, vertexBytes });

	GenerateQuadIndices(quadCount, m_batchIndices);
	p_batch.IndexBuffer->Allocate(indexBytes, OnyxRendering::Settings::EAccessSpecifier::STATIC_DRAW);
	p_batch.IndexBuffer->Upload(m_batchIndices.data(), OnyxRendering::RHI::BufferMemoryRange{ 0, indexBytes });

	p_batch.VertexArray->SetLayout(ChunkVertexLayout, *p_batch.VertexBuffer, *p_batch.IndexBuffer);

	p_batch.VertexCount = static_cast<uint32_t>(p_verts.size());
	p_batch.IndexCount = indexCount;
}

void Game::Rendering::ChunkRenderer::GenerateQuadIndices(uint32_t p_quadCount, std::vector<uint32_t>& p_out)
{
	p_out.resize(p_quadCount * 6);

	for (uint32_t q = 0; q < p_quadCount; ++q)
	{
		const uint32_t base = q * 4;
		p_out[q * 6 + 0] = base + 0;
		p_out[q * 6 + 1] = base + 2;
		p_out[q * 6 + 2] = base + 1;
		p_out[q * 6 + 3] = base + 0;
		p_out[q * 6 + 4] = base + 3;
		p_out[q * 6 + 5] = base + 2;
	}
}
