#pragma once

#include <memory>
#include <vector>

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

#include "OnyxRendering/Geometry/Vertex.h"
#include "OnyxRendering/RHI/IndexBuffer.h"
#include "OnyxRendering/Resources/AShader.h"
#include "OnyxRendering/Resources/IMesh.h"
#include "OnyxRendering/RHI/VertexArray.h"
#include "OnyxRendering/RHI/VertexBuffer.h"
#include "OnyxRendering/Core/ARenderPass.h"
#include "OnyxRendering/Settings/VertexAttribute.h"

namespace OnyxCore::Rendering::Passes
{
	class DebugPass : public OnyxRendering::Core::ARenderPass
	{
	public:
		DebugPass(OnyxRendering::Core::Renderer& p_renderer);
		~DebugPass() override = default;

		void Initialize();

		void PushAABB(const glm::vec3& p_min, const glm::vec3& p_max, const glm::vec4& p_color);
		void PushLine(const glm::vec3& p_a, const glm::vec3& p_b, const glm::vec4& p_color);

	protected:
		void OnBeginFrame(const OnyxRendering::Data::FrameDescriptor& p_frameInfo) override;
		void Draw(OnyxRendering::Data::PipelineState p_pipelineState) override;

	private:
		static constexpr OnyxRendering::Settings::VertexAttribute VertexLayout[] =
		{
			{ OnyxRendering::Settings::EDataType::FLOAT, 3, false },
			{ OnyxRendering::Settings::EDataType::FLOAT, 4, false },
			{ OnyxRendering::Settings::EDataType::FLOAT, 3, false },
			{ OnyxRendering::Settings::EDataType::FLOAT, 2, false },
			{ OnyxRendering::Settings::EDataType::FLOAT, 3, false }
		};

		struct LinesMesh : public OnyxRendering::Resources::IMesh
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

		std::vector<OnyxRendering::Geometry::Vertex> m_lineVerts;
		OnyxRendering::RHI::VertexArray m_vertexArray;
		OnyxRendering::RHI::VertexBuffer m_lineBuffer;
		OnyxRendering::RHI::IndexBuffer m_dummyIndexBuffer;
		OnyxRendering::Data::PipelineState m_debugState;
		LinesMesh m_mesh{*this};
		glm::mat4 m_viewProj = glm::mat4(1.0f);

		OnyxRendering::Resources::AShader* m_debugShader = nullptr;
	};
}
