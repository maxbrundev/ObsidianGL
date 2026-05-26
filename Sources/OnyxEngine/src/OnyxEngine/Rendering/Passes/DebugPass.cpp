#include "OnyxEngine/Rendering/Passes/DebugPass.h"

#include <ObsidianGL/FixedFunctionState.h>

#include "OnyxEngine/Geometry/Vertex.h"
#include "OnyxEngine/RHI/EBackendType.h"
#include "OnyxEngine/Resources/Loaders/ShaderLoader.h"
#include "OnyxEngine/Resources/Shaders/DebugGLSLShader.h"
#include "OnyxEngine/Rendering/Driver.h"
#include "OnyxEngine/Rendering/FrameInfo.h"
#include "OnyxEngine/Rendering/Renderer.h"
#include "OnyxEngine/Rendering/Settings/EComparaisonAlgorithm.h"
#include "OnyxEngine/Rendering/Settings/EPrimitiveMode.h"

OnyxEngine::Rendering::Passes::DebugPass::DebugPass(Renderer& p_renderer)
	: ARenderPass(p_renderer)
{
	m_debugState.DepthTest = true;
	m_debugState.DepthWriting = false;
	m_debugState.DepthFunc = Settings::EComparaisonAlgorithm::LESS_EQUAL;
	m_debugState.Culling = false;
	m_debugState.Blending = false;
	m_debugState.LineWidth = 2.0f;
}

void OnyxEngine::Rendering::Passes::DebugPass::Initialize()
{
	if constexpr (Driver::GetBackend() == RHI::EBackendType::OpenGL)
	{
		m_debugShader.reset(Resources::Loaders::ShaderLoader::CreateFromSource(
			Resources::Shaders::GetDebugVertexSource(),
			Resources::Shaders::GetDebugFragmentSource()));
	}
}

void OnyxEngine::Rendering::Passes::DebugPass::OnBeginFrame(const OnyxEngine::Rendering::FrameInfo& p_frameInfo)
{
	m_lineVerts.clear();

	if (p_frameInfo.Camera)
	{
		const glm::mat4 view = p_frameInfo.Camera->GetViewMatrix();
		const glm::mat4 proj = p_frameInfo.Camera->GetProjectionMatrix();
		m_viewProj = proj * view;
	}
}

void OnyxEngine::Rendering::Passes::DebugPass::PushAABB(const glm::vec3& p_min, const glm::vec3& p_max, const glm::vec4& p_color)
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

void OnyxEngine::Rendering::Passes::DebugPass::PushLine(const glm::vec3& p_a, const glm::vec3& p_b, const glm::vec4& p_color)
{
	const glm::vec3 noNormal(0.0f);
	const glm::vec2 noUV(0.0f);
	m_lineVerts.push_back({ p_a, p_color, noNormal, noUV });
	m_lineVerts.push_back({ p_b, p_color, noNormal, noUV });
}

void OnyxEngine::Rendering::Passes::DebugPass::Draw(OnyxEngine::Rendering::Data::PipelineState, OnyxEngine::SceneSystem::AScene*)
{
	if (m_lineVerts.empty()) return;

	Driver& driver = m_renderer.GetDriver();

	if (m_debugShader)
	{
		m_debugShader->Bind();
		m_debugShader->SetUniform("uMVP", m_viewProj);
	}
	else
	{
		driver.SetShader(0);
		ObsidianGL::FixedFunctionState fixedFunction;
		fixedFunction.ModelViewMatrix = glm::mat4(1.0f);
		fixedFunction.ProjectionMatrix = m_viewProj;
		driver.SetFixedFunction(fixedFunction);
	}

	uint64_t requiredSize = m_lineVerts.size() * sizeof(Geometry::Vertex);

	if (m_lineBuffer.GetSize() < requiredSize)
	{
		m_lineBuffer.Allocate(requiredSize, Rendering::Settings::EAccessSpecifier::DYNAMIC_DRAW);
		m_vertexArray.SetLayout(VertexLayout, m_lineBuffer, m_dummyIndexBuffer);
	}

	m_lineBuffer.Upload(m_lineVerts.data(), RHI::BufferMemoryRange{ 0, requiredSize });

	driver.Draw(m_debugState, m_mesh, Settings::EPrimitiveMode::LINES);
}
