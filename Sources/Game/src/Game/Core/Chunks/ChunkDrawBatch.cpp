#include "Game/Core/Chunks/ChunkDrawBatch.h"

void Game::Core::Chunks::ChunkDrawBatch::Bind() const
{
	if (VertexArray)
	{
		VertexArray->Bind();
	}
}

void Game::Core::Chunks::ChunkDrawBatch::Unbind() const
{
	if (VertexArray)
	{
		VertexArray->Unbind();
	}
}

void Game::Core::Chunks::ChunkDrawBatch::Reset()
{
	VertexArray.reset();
	IndexBuffer.reset();
	VertexBuffer.reset();
	VertexCount = 0;
	IndexCount = 0;
}
