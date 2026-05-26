#include "OnyxEngine/Resources/Material.h"

#include "OnyxEngine/Rendering/Settings/EUniformType.h"

OnyxEngine::Resources::Material::~Material()
{
	m_uniformsData.clear();
	m_shader = nullptr;
}

void OnyxEngine::Resources::Material::SetShader(AShader* p_shader)
{
	m_shader = p_shader;

	if (m_shader)
	{
		FillUniform();
	}
	else
	{
		m_uniformsData.clear();
	}
}

void OnyxEngine::Resources::Material::FillUniform()
{
	m_uniformsData.clear();

	if (m_shader)
	{
		for (const auto& uniformInfo : m_shader->Uniforms)
		{
			m_uniformsData.emplace(uniformInfo.Name, uniformInfo.DefaultValue);
		}
	}
}

void OnyxEngine::Resources::Material::Bind(Texture* p_emptyTexture) const
{
	if (!HasShader()) return;

	m_shader->Bind();

	using ET = Rendering::Settings::EUniformType;

	int textureSlot = 0;

	for (const auto& uniform : m_shader->Uniforms)
	{
		auto it = m_uniformsData.find(uniform.Name);

		if (it == m_uniformsData.end()) continue;

		const auto& value = it->second;

		switch (uniform.Type)
		{
		case ET::INT:
			if (value.type() == typeid(int))
			{
				m_shader->SetUniformInt(uniform.Name, std::any_cast<int>(value));
			}
			break;

		case ET::FLOAT:
			if (value.type() == typeid(float))
			{
				m_shader->SetUniformFloat(uniform.Name, std::any_cast<float>(value));
			}
			break;

		case ET::VEC2:
			if (value.type() == typeid(glm::vec2))
			{
				m_shader->SetUniformVec2(uniform.Name, std::any_cast<glm::vec2>(value));
			}
			break;

		case ET::VEC3:
			if (value.type() == typeid(glm::vec3))
			{
				m_shader->SetUniformVec3(uniform.Name, std::any_cast<glm::vec3>(value));
			}
			break;

		case ET::VEC4:
			if (value.type() == typeid(glm::vec4))
			{
				m_shader->SetUniformVec4(uniform.Name, std::any_cast<glm::vec4>(value));
			}
			break;

		case ET::MAT4:
			if (value.type() == typeid(glm::mat4))
			{
				m_shader->SetUniformMat4(uniform.Name, std::any_cast<glm::mat4>(value));
			}
			break;

		case ET::SAMPLER_2D:
			if (value.type() == typeid(Texture*))
			{
				auto* texture = std::any_cast<Texture*>(value);
				Texture* boundTexture = (texture && texture->GetTexture().IsValid())
					? texture
					: p_emptyTexture;

				if (boundTexture)
				{
					boundTexture->GetTexture().Bind(static_cast<uint32_t>(textureSlot));
				}

				m_shader->SetUniformInt(uniform.Name, textureSlot);
				++textureSlot;
			}
			break;

		default: break;
		}
	}
}

OnyxEngine::Data::StateMask OnyxEngine::Resources::Material::GenerateStateMask() const
{
	Data::StateMask mask;
	mask.DepthWriting = m_depthWriting;
	mask.DepthTest = m_depthTest;
	mask.ColorWriting = m_colorWriting;
	mask.Blendable = m_blendable;
	mask.BackFaceCulling = m_backFaceCulling;
	mask.FrontFaceCulling = m_frontFaceCulling;

	return mask;
}

bool OnyxEngine::Resources::Material::HasUniform(const std::string& p_name) const
{
	return m_uniformsData.contains(p_name);
}

void OnyxEngine::Resources::Material::SetBlendable(bool p_blendable) { m_blendable = p_blendable; }
void OnyxEngine::Resources::Material::SetBackFaceCulling(bool p_value) { m_backFaceCulling = p_value; }
void OnyxEngine::Resources::Material::SetFrontFaceCulling(bool p_value) { m_frontFaceCulling = p_value; }
void OnyxEngine::Resources::Material::SetDepthTest(bool p_value) { m_depthTest = p_value; }
void OnyxEngine::Resources::Material::SetDepthWriting(bool p_value) { m_depthWriting = p_value; }
void OnyxEngine::Resources::Material::SetColorWriting(bool p_value) { m_colorWriting = p_value; }
void OnyxEngine::Resources::Material::SetCastShadows(bool p_value) { m_castShadows = p_value; }
void OnyxEngine::Resources::Material::SetReceiveShadows(bool p_value) { m_receiveShadows = p_value; }
void OnyxEngine::Resources::Material::SetName(const std::string& p_name) { m_name = p_name; }
