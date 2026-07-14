#pragma once

#include <cstdint>
#include <vector>

#include <glm/mat4x4.hpp>

#include "OnyxRendering/Features/ARenderFeature.h"
#include "OnyxRendering/RHI/ShaderStorageBuffer.h"

namespace OnyxRendering::Features
{
	class LightingRenderFeature : public ARenderFeature
	{
	public:
		static constexpr uint32_t LIGHT_BINDING = 0;

		LightingRenderFeature(Core::Renderer& p_renderer);

		void UploadLights(const std::vector<glm::mat4>& p_lightMatrices);

	private:
		RHI::ShaderStorageBuffer m_shaderStorageBuffer;
	};
}
