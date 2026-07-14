#pragma once

#include <concepts>
#include <cstdint>
#include <string>
#include <string_view>
#include <unordered_map>

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <glm/mat3x3.hpp>
#include <glm/mat4x4.hpp>

#include "OnyxRendering/RHI/Common/TShaderStage.h"
#include "OnyxRendering/Settings/ShaderLinkingResult.h"
#include "OnyxRendering/Settings/UniformInfo.h"

namespace OnyxRendering::RHI
{
	template<typename T>
	concept UniformType =
		std::same_as<T, float> ||
		std::same_as<T, int> ||
		std::same_as<T, glm::vec2> ||
		std::same_as<T, glm::vec3> ||
		std::same_as<T, glm::vec4> ||
		std::same_as<T, glm::mat3> ||
		std::same_as<T, glm::mat4>;

	template<EBackendType Backend, class ProgramContext, class StageContext>
	class TShaderProgram final
	{
	public:
		using ShaderStageType = TShaderStage<Backend, StageContext>;

		TShaderProgram();
		~TShaderProgram();

		void Attach(const ShaderStageType& p_stage);
		void Detach(const ShaderStageType& p_stage);
		void DetachAll();

		OnyxRendering::Settings::ShaderLinkingResult Link();

		void Bind() const;
		void Unbind() const;

		void QueryUniforms();

		template<UniformType T>
		void SetUniform(std::string_view p_name, const T& p_value);

		template<UniformType T>
		T GetUniform(std::string_view p_name) const;

		const OnyxRendering::Settings::UniformInfo* GetUniformInfo(std::string_view p_name) const;
		const std::unordered_map<std::string, OnyxRendering::Settings::UniformInfo>& GetUniforms() const;

		uint32_t GetID() const;
		bool IsValid() const;

	private:
		ProgramContext m_context;
	};
}
