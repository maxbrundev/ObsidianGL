#pragma once

#include <cstdint>

#include "ObsidianGL/Buffers/FrameBuffer.h"

namespace ObsidianGL
{
	struct RenderTarget
	{
		Buffers::ColorBuffer* ColorBuffer = nullptr;
		Buffers::DepthBuffer* DepthBuffer = nullptr;
		uint32_t Width = 0;
		uint32_t Height = 0;

		uint32_t ColorTextureId = 0;
		uint32_t DepthTextureId = 0;

		RenderTarget() = default;

		~RenderTarget()
		{
			delete ColorBuffer;
			delete DepthBuffer;
		}

		RenderTarget(const RenderTarget&) = delete;
		RenderTarget& operator=(const RenderTarget&) = delete;

		void Initialize(uint32_t p_width, uint32_t p_height)
		{
			Width = p_width;
			Height = p_height;
			ColorBuffer = new Buffers::ColorBuffer(p_width, p_height);
			DepthBuffer = new Buffers::DepthBuffer(p_width, p_height);
		}

		void Resize(uint32_t p_width, uint32_t p_height)
		{
			if (Width == p_width && Height == p_height)
			{
				return;
			}

			Width = p_width;
			Height = p_height;

			if (ColorBuffer)
			{
				ColorBuffer->Resize(p_width, p_height);
			}

			if (DepthBuffer)
			{
				DepthBuffer->Resize(p_width, p_height);
			}
		}
	};
}