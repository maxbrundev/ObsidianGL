#pragma once

#include <cstdint>

#include "ObsidianGL/BufferObject.h"
#include "ObsidianGL/CommandBuffer.h"
#include "ObsidianGL/DrawCommand.h"
#include "ObsidianGL/Shading/Sampler.h"

#include "ObsidianGL/API/Export.h"

namespace ObsidianGL
{
	OBSIDIANGL_API void Initialize(uint16_t p_width, uint16_t p_height);
	OBSIDIANGL_API void Resize(uint16_t p_width, uint16_t p_height);
	OBSIDIANGL_API void Shutdown();

	OBSIDIANGL_API void Submit(const CommandBuffer& p_commandBuffer);
	OBSIDIANGL_API void Present();

	OBSIDIANGL_API void Dispatch(const DrawCommand& p_command);

	OBSIDIANGL_API uint32_t CreateBuffer();
	OBSIDIANGL_API void DeleteBuffer(uint32_t p_buffer);
	OBSIDIANGL_API void SetBufferData(uint32_t p_buffer, const void* p_data, uint32_t p_sizeInBytes);
	OBSIDIANGL_API BufferObject* GetBuffer(uint32_t p_buffer);

	OBSIDIANGL_API void BindUniformBufferBase(uint32_t p_bindingPoint, uint32_t p_buffer);
	OBSIDIANGL_API bool GetUBOData(uint32_t p_bindingPoint, size_t p_offset, size_t p_size, void* p_data);

	OBSIDIANGL_API void BindShaderStorageBufferBase(uint32_t p_bindingPoint, uint32_t p_buffer);
	OBSIDIANGL_API bool GetSSBOData(uint32_t p_bindingPoint, size_t p_offset, size_t p_size, void* p_data);
	OBSIDIANGL_API size_t GetSSBOSize(uint32_t p_bindingPoint);

	OBSIDIANGL_API uint32_t CreateTexture();
	OBSIDIANGL_API void DeleteTexture(uint32_t p_texture);
	OBSIDIANGL_API void SetTextureData(uint32_t p_texture, uint32_t p_width, uint32_t p_height, uint16_t p_format, const void* p_data);
	OBSIDIANGL_API void SetTextureFaceData(uint32_t p_texture, uint32_t p_face, uint32_t p_width, uint32_t p_height, uint16_t p_format, const void* p_data);
	OBSIDIANGL_API void SetTextureParameter(uint32_t p_texture, uint16_t p_param, uint16_t p_value);

	OBSIDIANGL_API Shading::Sampler2D MakeSampler2D(uint32_t p_texture);
	OBSIDIANGL_API Shading::SamplerCube MakeSamplerCube(uint32_t p_texture);

	OBSIDIANGL_API uint32_t CreateRenderTarget(uint32_t p_width, uint32_t p_height);
	OBSIDIANGL_API void DeleteRenderTarget(uint32_t p_renderTarget);
	OBSIDIANGL_API void ResizeRenderTarget(uint32_t p_renderTarget, uint32_t p_width, uint32_t p_height);
	OBSIDIANGL_API void ClearTarget(uint32_t p_renderTarget, uint8_t p_flags);
	OBSIDIANGL_API void SetRenderTargetColorTexture(uint32_t p_renderTarget, uint32_t p_texture);
	OBSIDIANGL_API void SetRenderTargetDepthTexture(uint32_t p_renderTarget, uint32_t p_texture);

	OBSIDIANGL_API void ReadPixels(uint32_t p_renderTarget, int32_t p_x, int32_t p_y, uint32_t p_width, uint32_t p_height, void* p_outData);
	OBSIDIANGL_API void Blit(uint32_t p_source, uint32_t p_destination, int32_t p_sourceX0, int32_t p_sourceY0, int32_t p_sourceX1, int32_t p_sourceY1, int32_t p_destinationX0, int32_t p_destinationY0, int32_t p_destinationX1, int32_t p_destinationY1, uint8_t p_mask);

	OBSIDIANGL_API uint32_t* GetFrameBufferData();
	OBSIDIANGL_API uint32_t GetFrameBufferPitch();
	OBSIDIANGL_API uint32_t GetFrameBufferWidth();
	OBSIDIANGL_API uint32_t GetFrameBufferHeight();
}