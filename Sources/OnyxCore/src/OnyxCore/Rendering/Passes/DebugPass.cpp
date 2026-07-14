#include "OnyxCore/Rendering/Passes/DebugPass.h"


#include "OnyxRendering/Geometry/Vertex.h"
#include "OnyxRendering/RHI/EBackendType.h"
#include "OnyxRendering/Driver.h"

#include "OnyxCore/Global/ServiceLocator.h"
#include "OnyxCore/Managers/ShaderManager.h"
#include "OnyxCore/Rendering/Shaders/DebugShader.h"
#include "OnyxRendering/Data/FrameDescriptor.h"
#include "OnyxRendering/Core/Renderer.h"
#include "OnyxRendering/Settings/EComparaisonAlgorithm.h"
#include "OnyxRendering/Settings/EPrimitiveMode.h"

OnyxCore::Rendering::Passes::DebugPass::DebugPass(OnyxRendering::Core::Renderer& p_renderer)
	: OnyxRendering::Core::ARenderPass(p_renderer)
{
	m_debugState.DepthTest = true;
	m_debugState.DepthWriting = false;
	m_debugState.DepthFunc = OnyxRendering::Settings::EComparaisonAlgorithm::LESS_EQUAL;
	m_debugState.Culling = false;
	m_debugState.Blending = false;
	m_debugState.LineWidth = 2.0f;
}

void OnyxCore::Rendering::Passes::DebugPass::Initialize()
{
	if constexpr (OnyxRendering::Driver::GetBackend() == OnyxRendering::RHI::EBackendType::OpenGL)
	{
		m_debugShader = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::ShaderManager>().LoadResource(":Shaders/Debug.glsl");
	}
	else
	{
		m_debugShader = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::ShaderManager>().CreateShader<OnyxCore::Rendering::Shaders::DebugShader>("Debug");
	}
}

void OnyxCore::Rendering::Passes::DebugPass::OnBeginFrame(const OnyxRendering::Data::FrameDescriptor& p_frameInfo)
{
	m_lineVerts.clear();

	if (p_frameInfo.Camera)
	{
		const glm::mat4 view = p_frameInfo.Camera->GetViewMatrix();
		const glm::mat4 proj = p_frameInfo.Camera->GetProjectionMatrix();
		m_viewProj = proj * view;
	}
}

void OnyxCore::Rendering::Passes::DebugPass::PushAABB(const glm::vec3& p_min, const glm::vec3& p_max, const glm::vec4& p_color)
{
	const glm::vec3 corners[8] = {
		{p_min.x, p_min.y, p_min.z}, {p_max.x, p_min.y, p_min.z},
		{p_max.x, p_min.y, p_max.z}, {p_min.x, p_min.y, p_max.z},
		{p_min.x, p_max.y, p_min.z}, {p_max.x, p_max.y, p_min.z},
		{p_max.x, p_max.y, p_max.z}, {p_min.x, p_max.y, p_max.z}
	};

	const int edges[12][2] = {
		{0,1},{1,2},{2,3},{3,0},
		{4,5},{5,6},{6,7},{7,4},
		{0,4},{1,5},{2,6},{3,7}
	};

	const glm::vec3 noNormal(0.0f);
	const glm::vec2 noUV(0.0f);

	for (const auto& edge : edges)
	{
		m_lineVerts.push_back({ corners[edge[0]], p_color, noNormal, noUV });
		m_lineVerts.push_back({ corners[edge[1]], p_color, noNormal, noUV });
	}
}

void OnyxCore::Rendering::Passes::DebugPass::PushLine(const glm::vec3& p_a, const glm::vec3& p_b, const glm::vec4& p_color)
{
	const glm::vec3 noNormal(0.0f);
	const glm::vec2 noUV(0.0f);
	m_lineVerts.push_back({ p_a, p_color, noNormal, noUV });
	m_lineVerts.push_back({ p_b, p_color, noNormal, noUV });
}

void OnyxCore::Rendering::Passes::DebugPass::Draw(OnyxRendering::Data::PipelineState)
{
	if (m_lineVerts.empty()) return;

	OnyxRendering::Driver& driver = m_renderer.GetDriver();

	if (!m_debugShader)
	{
		return;
	}

	m_debugShader->Bind();
	m_debugShader->SetUniform("uMVP", m_viewProj);

	uint64_t requiredSize = m_lineVerts.size() * sizeof(OnyxRendering::Geometry::Vertex);

	if (m_lineBuffer.GetSize() < requiredSize)
	{
		m_lineBuffer.Allocate(requiredSize, OnyxRendering::Settings::EAccessSpecifier::DYNAMIC_DRAW);
		m_vertexArray.SetLayout(VertexLayout, m_lineBuffer, m_dummyIndexBuffer);
	}

	m_lineBuffer.Upload(m_lineVerts.data(), OnyxRendering::RHI::BufferMemoryRange{ 0, requiredSize });

	driver.Draw(m_debugState, m_mesh, OnyxRendering::Settings::EPrimitiveMode::LINES);
}
