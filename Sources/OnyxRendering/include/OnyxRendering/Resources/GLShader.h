#pragma once

#include <string>

#include "OnyxRendering/RHI/ShaderProgram.h"
#include "OnyxRendering/Resources/AShader.h"

namespace OnyxRendering::Resources::Loaders
{
	class ShaderLoader;
}

namespace OnyxRendering::Resources
{
	class GLShader : public AShader
	{
		friend class Loaders::ShaderLoader;

	public:
		~GLShader() override = default;

		void Bind() override;
		void Unbind() override;

		void QueryUniforms() override;

		void SetUniformInt(const std::string& p_name, int p_value) override;
		void SetUniformFloat(const std::string& p_name, float p_value) override;
		void SetUniformVec2(const std::string& p_name, const glm::vec2& p_value) override;
		void SetUniformVec3(const std::string& p_name, const glm::vec3& p_value) override;
		void SetUniformVec4(const std::string& p_name, const glm::vec4& p_value) override;
		void SetUniformMat4(const std::string& p_name, const glm::mat4& p_value) override;
		void SetUniformMat3(const std::string& p_name, const glm::mat3& p_value) override;

		uint32_t GetProgramID() const { return m_program.GetID(); }

	private:
		GLShader() = default;

		RHI::ShaderProgram m_program;
	};
}
