#include "OnyxRendering/Features/LightingRenderFeature.h"

#include "OnyxRendering/Core/Renderer.h"
#include "OnyxRendering/Driver.h"

#if !defined(ONYX_BACKEND_OPENGL)
#include "OnyxRendering/RHI/Software/SWBackend.h"
#endif

OnyxRendering::Features::LightingRenderFeature::LightingRenderFeature(Core::Renderer& p_renderer) :
ARenderFeature(p_renderer, "Lighting")
{
}

void OnyxRendering::Features::LightingRenderFeature::UploadLights(const std::vector<glm::mat4>& p_lightMatrices)
{
	if constexpr (Driver::GetBackend() == RHI::EBackendType::OpenGL)
	{
		m_shaderStorageBuffer.Allocate(p_lightMatrices.size() * sizeof(glm::mat4), Settings::EAccessSpecifier::STREAM_DRAW);

		if (!p_lightMatrices.empty())
		{
			m_shaderStorageBuffer.Upload(p_lightMatrices.data());
		}

		m_shaderStorageBuffer.BindIndexed(LIGHT_BINDING);
	}
#if !defined(ONYX_BACKEND_OPENGL)
	else
	{
		if (auto* context = RHI::GetActiveSWContext())
		{
			context->Lights = p_lightMatrices;
		}
	}
#endif
}
