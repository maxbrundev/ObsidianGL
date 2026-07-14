#include "OnyxRendering/Resources/Material.h"

#include <any>

#include "OnyxRendering/Settings/EUniformType.h"

namespace
{
	OnyxRendering::Resources::MaterialPropertyType ToPropertyValue(OnyxRendering::Settings::EUniformType p_type, const std::any& p_value)
	{
		using ET = OnyxRendering::Settings::EUniformType;

		switch (p_type)
		{
		case ET::INT:
			if (p_value.type() == typeid(int))
			{
				return std::any_cast<int>(p_value);
			}
			break;

		case ET::FLOAT:
			if (p_value.type() == typeid(float))
			{
				return std::any_cast<float>(p_value);
			}
			break;

		case ET::VEC2:
			if (p_value.type() == typeid(glm::vec2))
			{
				return std::any_cast<glm::vec2>(p_value);
			}
			break;

		case ET::VEC3:
			if (p_value.type() == typeid(glm::vec3))
			{
				return std::any_cast<glm::vec3>(p_value);
			}
			break;

		case ET::VEC4:
			if (p_value.type() == typeid(glm::vec4))
			{
				return std::any_cast<glm::vec4>(p_value);
			}
			break;

		case ET::MAT3:
			if (p_value.type() == typeid(glm::mat3))
			{
				return std::any_cast<glm::mat3>(p_value);
			}
			break;

		case ET::MAT4:
			if (p_value.type() == typeid(glm::mat4))
			{
				return std::any_cast<glm::mat4>(p_value);
			}
			break;

		case ET::SAMPLER_2D:
		case ET::SAMPLER_CUBE:
			if (p_value.type() == typeid(OnyxRendering::Resources::Texture*))
			{
				return std::any_cast<OnyxRendering::Resources::Texture*>(p_value);
			}
			return static_cast<OnyxRendering::Resources::Texture*>(nullptr);

		default:
			break;
		}

		return std::monostate{};
	}
}

OnyxRendering::Resources::Material::~Material()
{
	m_properties.clear();
	m_shader = nullptr;
}

void OnyxRendering::Resources::Material::SetShader(AShader* p_shader)
{
	m_shader = p_shader;

	if (m_shader)
	{
		FillUniform();
	}
	else
	{
		m_properties.clear();
	}
}

void OnyxRendering::Resources::Material::FillUniform()
{
	m_properties.clear();

	if (m_shader)
	{
		for (const auto& uniformInfo : m_shader->Uniforms)
		{
			const MaterialPropertyType defaultValue = ToPropertyValue(uniformInfo.Type, uniformInfo.DefaultValue);

			MaterialProperty property;
			property.Value = defaultValue;
			property.DefaultValue = defaultValue;
			property.SingleUse = false;

			m_properties.emplace(uniformInfo.Name, property);
		}
	}
}

void OnyxRendering::Resources::Material::Bind(Texture* p_emptyTexture)
{
	if (!HasShader()) return;

	m_shader->Bind();

	int textureSlot = 0;

	for (const auto& uniform : m_shader->Uniforms)
	{
		auto it = m_properties.find(uniform.Name);

		if (it == m_properties.end()) continue;

		MaterialProperty& property = it->second;

		BindProperty(uniform.Name, property.Value, textureSlot, p_emptyTexture);

		if (property.SingleUse)
		{
			property.Value = property.DefaultValue;
		}
	}
}

void OnyxRendering::Resources::Material::BindProperty(const std::string& p_name, const MaterialPropertyType& p_value, int& p_textureSlot, Texture* p_emptyTexture) const
{
	if (std::holds_alternative<int>(p_value))
	{
		m_shader->SetUniformInt(p_name, std::get<int>(p_value));
	}
	else if (std::holds_alternative<float>(p_value))
	{
		m_shader->SetUniformFloat(p_name, std::get<float>(p_value));
	}
	else if (std::holds_alternative<glm::vec2>(p_value))
	{
		m_shader->SetUniformVec2(p_name, std::get<glm::vec2>(p_value));
	}
	else if (std::holds_alternative<glm::vec3>(p_value))
	{
		m_shader->SetUniformVec3(p_name, std::get<glm::vec3>(p_value));
	}
	else if (std::holds_alternative<glm::vec4>(p_value))
	{
		m_shader->SetUniformVec4(p_name, std::get<glm::vec4>(p_value));
	}
	else if (std::holds_alternative<glm::mat3>(p_value))
	{
		m_shader->SetUniformMat3(p_name, std::get<glm::mat3>(p_value));
	}
	else if (std::holds_alternative<glm::mat4>(p_value))
	{
		m_shader->SetUniformMat4(p_name, std::get<glm::mat4>(p_value));
	}
	else if (std::holds_alternative<Texture*>(p_value))
	{
		Texture* texture = std::get<Texture*>(p_value);
		Texture* boundTexture = (texture && texture->GetTexture().IsValid()) ? texture : p_emptyTexture;

		if (boundTexture)
		{
			boundTexture->GetTexture().Bind(static_cast<uint32_t>(p_textureSlot));
		}

		m_shader->SetUniformInt(p_name, p_textureSlot);
		++p_textureSlot;
	}
}

OnyxRendering::Data::StateMask OnyxRendering::Resources::Material::GenerateStateMask() const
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

bool OnyxRendering::Resources::Material::HasUniform(const std::string& p_name) const
{
	return m_properties.contains(p_name);
}

void OnyxRendering::Resources::Material::SetBlendable(bool p_blendable) { m_blendable = p_blendable; }
void OnyxRendering::Resources::Material::SetBackFaceCulling(bool p_value) { m_backFaceCulling = p_value; }
void OnyxRendering::Resources::Material::SetFrontFaceCulling(bool p_value) { m_frontFaceCulling = p_value; }
void OnyxRendering::Resources::Material::SetDepthTest(bool p_value) { m_depthTest = p_value; }
void OnyxRendering::Resources::Material::SetDepthWriting(bool p_value) { m_depthWriting = p_value; }
void OnyxRendering::Resources::Material::SetColorWriting(bool p_value) { m_colorWriting = p_value; }
void OnyxRendering::Resources::Material::SetCastShadows(bool p_value) { m_castShadows = p_value; }
void OnyxRendering::Resources::Material::SetReceiveShadows(bool p_value) { m_receiveShadows = p_value; }
void OnyxRendering::Resources::Material::SetDrawOrder(int p_order) { m_drawOrder = p_order; }
void OnyxRendering::Resources::Material::SetGPUInstances(int p_instances) { m_gpuInstances = p_instances; }
void OnyxRendering::Resources::Material::SetName(const std::string& p_name) { m_name = p_name; }
