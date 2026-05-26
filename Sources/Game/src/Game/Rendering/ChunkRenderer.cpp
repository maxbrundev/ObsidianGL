#include "Game/Rendering/ChunkRenderer.h"

#include <OnyxEngine/Debug/Logger.h>
#include <OnyxEngine/RHI/EBackendType.h>
#include <OnyxEngine/RHI/IndexBuffer.h>
#include <OnyxEngine/RHI/VertexArray.h>
#include <OnyxEngine/RHI/VertexBuffer.h>
#include <OnyxEngine/Rendering/Settings/EAccessSpecifier.h>
#include <OnyxEngine/Rendering/Settings/EPrimitiveMode.h>
#include <OnyxEngine/Rendering/Settings/VertexAttribute.h>
#include <OnyxEngine/Resources/Loaders/ShaderLoader.h>
#include <OnyxEngine/Resources/Loaders/TextureLoader.h>
#include <OnyxEngine/Resources/Shader.inl>

#include "Game/Core/World/Settings/WorldSettings.h"
#include "Game/Resources/Shaders/TerrainGLSLShader.h"
#include "Game/Resources/Shaders/TerrainShader.h"

static constexpr OnyxEngine::Rendering::Settings::VertexAttribute ChunkVertexLayout[] =
{
	{ OnyxEngine::Rendering::Settings::EDataType::FLOAT, 3, false },
	{ OnyxEngine::Rendering::Settings::EDataType::FLOAT, 4, false },
	{ OnyxEngine::Rendering::Settings::EDataType::FLOAT, 3, false },
	{ OnyxEngine::Rendering::Settings::EDataType::FLOAT, 2, false }
};

void Game::Rendering::ChunkRenderer::Initialize(OnyxEngine::Rendering::Driver& p_driver)
{
	if constexpr (OnyxEngine::Rendering::Driver::GetBackend() == OnyxEngine::RHI::EBackendType::OpenGL)
	{
		auto* shader = OnyxEngine::Resources::Loaders::ShaderLoader::CreateFromSource(Game::Resources::Shaders::GetTerrainVertexSource(), Game::Resources::Shaders::GetTerrainFragmentSource());

		if (!shader)
		{
			ONYX_LOG_ERROR("ChunkRenderer: failed to compile terrain GLSL shader");
		}

		m_terrainShader.reset(shader);
	}
	else
	{
		m_terrainShader = std::make_unique<OnyxEngine::Resources::Shader<Game::Resources::Shaders::TerrainShader>>(p_driver);
	}

	m_atlasTexture = OnyxEngine::Resources::Loaders::TextureLoader::Create(
		"terrain.png",
		OnyxEngine::Rendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_LINEAR,
		OnyxEngine::Rendering::Settings::ETextureFilteringMode::NEAREST,
		OnyxEngine::Rendering::Settings::EWrapMode::CLAMP_TO_EDGE,
		OnyxEngine::Rendering::Settings::EWrapMode::CLAMP_TO_EDGE,
		true
	);

	if (!m_atlasTexture)
	{
		ONYX_LOG_ERROR("ChunkRenderer: failed to load terrain.png");
	}
}

void Game::Rendering::ChunkRenderer::Shutdown()
{
	if (m_atlasTexture)
	{
		OnyxEngine::Resources::Loaders::TextureLoader::Destroy(m_atlasTexture);
		m_atlasTexture = nullptr;
	}
}

void Game::Rendering::ChunkRenderer::UploadChunkMesh(Game::Core::Chunks::Chunk& p_chunk, const Game::Core::Mesh::ChunkMeshData& p_meshData)
{
	UploadBatch(p_chunk.OpaqueBatch, p_meshData.OpaqueVertices);
	UploadBatch(p_chunk.WaterBatch, p_meshData.WaterVertices);
}

void Game::Rendering::ChunkRenderer::DrawOpaque(OnyxEngine::Rendering::Data::PipelineState p_pso, const std::unordered_map<Game::Core::Chunks::ChunkKey, Game::Core::Chunks::Chunk*, Game::Core::Chunks::ChunkKeyHash>& p_chunks, int p_playerCX, int p_playerCZ, int p_renderDistance, const OnyxEngine::Data::Frustum& p_frustum, OnyxEngine::Rendering::Driver& p_driver)
{
	m_atlasTexture->GetTexture().Bind(0);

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

			p_driver.Draw(p_pso, chunk->OpaqueBatch, OnyxEngine::Rendering::Settings::EPrimitiveMode::TRIANGLES);
		}
	}
}

void Game::Rendering::ChunkRenderer::DrawWater(OnyxEngine::Rendering::Data::PipelineState p_pso, const std::unordered_map<Game::Core::Chunks::ChunkKey, Game::Core::Chunks::Chunk*, Game::Core::Chunks::ChunkKeyHash>& p_chunks, int p_playerCX, int p_playerCZ, int p_renderDistance, const OnyxEngine::Data::Frustum& p_frustum, OnyxEngine::Rendering::Driver& p_driver)
{
	m_atlasTexture->GetTexture().Bind(0);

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

			p_driver.Draw(p_pso, chunk->WaterBatch, OnyxEngine::Rendering::Settings::EPrimitiveMode::TRIANGLES);
		}
	}
}

void Game::Rendering::ChunkRenderer::UploadBatch(Game::Core::Chunks::ChunkDrawBatch& p_batch, const std::vector<OnyxEngine::Geometry::Vertex>& p_verts)
{
	if (p_verts.empty())
	{
		p_batch.Reset();
		p_batch.VertexCount = 0;
		p_batch.IndexCount = 0;

		return;
	}

	const uint64_t vertexBytes = p_verts.size() * sizeof(OnyxEngine::Geometry::Vertex);
	const uint32_t quadCount = static_cast<uint32_t>(p_verts.size()) / 4;
	const uint32_t indexCount = quadCount * 6;
	const uint64_t indexBytes = indexCount * sizeof(uint32_t);

	p_batch.VertexBuffer = std::make_unique<OnyxEngine::RHI::VertexBuffer>();
	p_batch.IndexBuffer = std::make_unique<OnyxEngine::RHI::IndexBuffer>();
	p_batch.VertexArray = std::make_unique<OnyxEngine::RHI::VertexArray>();

	p_batch.VertexBuffer->Allocate(vertexBytes, OnyxEngine::Rendering::Settings::EAccessSpecifier::STATIC_DRAW);
	p_batch.VertexBuffer->Upload(p_verts.data(), OnyxEngine::RHI::BufferMemoryRange{ 0, vertexBytes });

	GenerateQuadIndices(quadCount, m_batchIndices);
	p_batch.IndexBuffer->Allocate(indexBytes, OnyxEngine::Rendering::Settings::EAccessSpecifier::STATIC_DRAW);
	p_batch.IndexBuffer->Upload(m_batchIndices.data(), OnyxEngine::RHI::BufferMemoryRange{ 0, indexBytes });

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
