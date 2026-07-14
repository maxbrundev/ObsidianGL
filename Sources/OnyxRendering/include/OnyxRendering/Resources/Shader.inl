#pragma once

#include <cstring>

#include <ObsidianGL/ObsidianGL.h>

#include "OnyxRendering/Resources/Shader.h"
#include "OnyxRendering/RHI/Software/SWBackend.h"

namespace OnyxRendering::Resources
{
	template<DerivedFromIProgram T>
	void Shader<T>::Write(const std::string& p_name, const void* p_data, size_t p_size)
	{
		auto it = m_offsetsByName.find(p_name);

		if (it == m_offsetsByName.end())
		{
			return;
		}

		if (it->second + p_size > m_uniformBuffer.size())
		{
			return;
		}

		std::memcpy(m_uniformBuffer.data() + it->second, p_data, p_size);
	}

	template<DerivedFromIProgram T>
	void Shader<T>::Bind()
	{
		if (auto* context = RHI::GetActiveSWContext())
		{
			context->ActiveShader = &m_program->GetShader();
			context->ActiveUniforms = m_uniformBuffer.data();
			context->ActiveUniformSize = static_cast<uint32_t>(m_uniformBuffer.size());
		}
	}

	template<DerivedFromIProgram T>
	void Shader<T>::Unbind()
	{
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformInt(const std::string& p_name, int p_value)
	{
		auto typeIt = m_typesByName.find(p_name);

		if (typeIt != m_typesByName.end() && typeIt->second == OnyxRendering::Settings::EUniformType::SAMPLER_2D)
		{
			uint32_t textureId = 0;

			if (auto* context = RHI::GetActiveSWContext(); context && p_value >= 0 && p_value < 16)
			{
				textureId = context->BoundTextures[p_value];
			}

			ObsidianGL::Shading::Sampler2D sampler = ObsidianGL::MakeSampler2D(textureId);

			Write(p_name, &sampler, sizeof(sampler));

			return;
		}

		if (typeIt != m_typesByName.end() && typeIt->second == OnyxRendering::Settings::EUniformType::SAMPLER_CUBE)
		{
			uint32_t textureId = 0;

			if (auto* context = RHI::GetActiveSWContext(); context && p_value >= 0 && p_value < 16)
			{
				textureId = context->BoundTextures[p_value];
			}

			ObsidianGL::Shading::SamplerCube sampler = ObsidianGL::MakeSamplerCube(textureId);

			Write(p_name, &sampler, sizeof(sampler));

			return;
		}

		Write(p_name, &p_value, sizeof(p_value));
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformFloat(const std::string& p_name, float p_value)
	{
		Write(p_name, &p_value, sizeof(p_value));
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformVec2(const std::string& p_name, const glm::vec2& p_value)
	{
		Write(p_name, &p_value, sizeof(p_value));
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformVec3(const std::string& p_name, const glm::vec3& p_value)
	{
		Write(p_name, &p_value, sizeof(p_value));
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformVec4(const std::string& p_name, const glm::vec4& p_value)
	{
		Write(p_name, &p_value, sizeof(p_value));
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformMat3(const std::string& p_name, const glm::mat3& p_value)
	{
		Write(p_name, &p_value, sizeof(p_value));
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformMat4(const std::string& p_name, const glm::mat4& p_value)
	{
		Write(p_name, &p_value, sizeof(p_value));
	}
}
