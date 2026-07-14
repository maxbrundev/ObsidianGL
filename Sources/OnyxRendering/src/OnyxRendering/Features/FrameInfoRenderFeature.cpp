#include "OnyxRendering/Features/FrameInfoRenderFeature.h"

#include <functional>

#include "OnyxDebug/Assertion.h"

#include "OnyxRendering/Core/Renderer.h"
#include "OnyxRendering/Resources/IMesh.h"
#include "OnyxRendering/Resources/Material.h"

OnyxRendering::Features::FrameInfoRenderFeature::FrameInfoRenderFeature(Core::Renderer& p_renderer) :
ARenderFeature(p_renderer, "FrameInfo"),
m_isFrameInfoDataValid(true)
{
}

const OnyxRendering::Data::FrameInfo& OnyxRendering::Features::FrameInfoRenderFeature::GetFrameInfo() const
{
	ONYX_ASSERT(m_isFrameInfoDataValid, "Invalid FrameInfo data! Make sure to retrieve frame info after the frame got fully rendered");

	return m_frameInfo;
}

void OnyxRendering::Features::FrameInfoRenderFeature::OnBeginFrame(const OnyxRendering::Data::FrameDescriptor&)
{
	m_frameInfo.BatchCount = 0;
	m_frameInfo.InstanceCount = 0;
	m_frameInfo.PolyCount = 0;
	m_frameInfo.VertexCount = 0;

	m_isFrameInfoDataValid = false;
}

void OnyxRendering::Features::FrameInfoRenderFeature::OnEndFrame()
{
	m_isFrameInfoDataValid = true;
}

void OnyxRendering::Features::FrameInfoRenderFeature::OnAfterDraw(const OnyxRendering::Entities::Drawable& p_drawable)
{
	constexpr uint32_t VERTICES_PER_POLYGON = 3;

	const int instances = p_drawable.Material ? p_drawable.Material->GetGPUInstances() : 0;

	if (instances > 0 && p_drawable.Mesh)
	{
		++m_frameInfo.BatchCount;
		m_frameInfo.InstanceCount += instances;
		m_frameInfo.PolyCount += (p_drawable.Mesh->GetIndexCount() / VERTICES_PER_POLYGON) * instances;
		m_frameInfo.VertexCount += p_drawable.Mesh->GetVertexCount() * instances;
	}
}
