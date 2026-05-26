#pragma once

#include <memory>
#include <vector>

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

#include "OnyxEngine/Geometry/Vertex.h"
#include "OnyxEngine/RHI/IndexBuffer.h"
#include "OnyxEngine/Resources/AShader.h"
#include "OnyxEngine/Resources/IMesh.h"
#include "OnyxEngine/RHI/VertexArray.h"
#include "OnyxEngine/RHI/VertexBuffer.h"
#include "OnyxEngine/Rendering/Passes/ARenderPass.h"
#include "OnyxEngine/Rendering/Settings/VertexAttribute.h"

namespace OnyxEngine::Rendering::Passes
{
	class DebugPass : public ARenderPass
	{
	public:
		DebugPass(Renderer& p_renderer);
		~DebugPass() override = default;

		void Initialize();

		void OnBeginFrame(const FrameInfo& p_frameInfo) override;
		void OnEndFrame() override {}
		void Draw(Data::PipelineState p_pso, SceneSystem::AScene* p_scene) override;

		void PushAABB(const glm::vec3& p_min, const glm::vec3& p_max, const glm::vec4& p_color);
		void PushLine(const glm::vec3& p_a, const glm::vec3& p_b, const glm::vec4& p_color);

	private:
		static constexpr Settings::VertexAttribute VertexLayout[] =
		{
			{ Settings::EDataType::FLOAT, 3, false },
			{ Settings::EDataType::FLOAT, 4, false },
			{ Settings::EDataType::FLOAT, 3, false },
			{ Settings::EDataType::FLOAT, 2, false }
		};

		struct LinesMesh : public Resources::IMesh
		{
			DebugPass& m_owner;
			LinesMesh(DebugPass& p_owner) : m_owner(p_owner) {}

			void Bind() const override { m_owner.m_vertexArray.Bind(); }
			void Unbind() const override { m_owner.m_vertexArray.Unbind(); }

			uint32_t GetVertexCount() const override { return static_cast<uint32_t>(m_owner.m_lineVerts.size()); }
			uint32_t GetIndexCount() const override { return 0; }
			uint32_t GetVertexBufferID() const override { return m_owner.m_lineBuffer.GetID(); }
			uint32_t GetIndexBufferID() const override { return 0; }
		};

		std::vector<Geometry::Vertex> m_lineVerts;
		RHI::VertexArray m_vertexArray;
		RHI::VertexBuffer m_lineBuffer;
		RHI::IndexBuffer m_dummyIndexBuffer;
		Data::PipelineState m_debugState;
		LinesMesh m_mesh{*this};
		glm::mat4 m_viewProj = glm::mat4(1.0f);

		std::unique_ptr<Resources::AShader> m_debugShader;
	};
}
