#pragma once

#include <string>
#include <unordered_map>
#include <variant>

#include "OnyxRendering/Data/StateMask.h"
#include "OnyxRendering/Resources/AShader.h"
#include "OnyxRendering/Resources/Texture.h"
#include "OnyxRendering/Resources/MaterialProperty.h"

namespace OnyxRendering::Resources
{
	class Material
	{
	public:
		Material() = default;
		~Material();

		void SetShader(AShader* p_shader);
		void FillUniform();

		void Bind(Texture* p_emptyTexture = nullptr);
		void Unbind() const {}

		template<typename T>
		void SetUniform(const std::string& p_name, const T& p_value, bool p_singleUse = false)
		{
			auto it = m_properties.find(p_name);

			if (it != m_properties.end())
			{
				it->second.Value = p_value;
				it->second.SingleUse = p_singleUse;
			}
		}

		template<typename T>
		T GetUniform(const std::string& p_name) const
		{
			auto it = m_properties.find(p_name);

			if (it != m_properties.end() && std::holds_alternative<T>(it->second.Value))
			{
				return std::get<T>(it->second.Value);
			}

			return T{};
		}

		Data::StateMask GenerateStateMask() const;

		void SetBlendable(bool p_blendable);
		void SetBackFaceCulling(bool p_backFaceCulling);
		void SetFrontFaceCulling(bool p_frontFaceCulling);
		void SetDepthTest(bool p_depthTest);
		void SetDepthWriting(bool p_depthWriting);
		void SetColorWriting(bool p_colorWriting);
		void SetCastShadows(bool p_castShadows);
		void SetReceiveShadows(bool p_receiveShadows);
		void SetDrawOrder(int p_order);
		void SetGPUInstances(int p_instances);
		void SetName(const std::string& p_name);

		AShader* GetShader() const { return m_shader; }
		const std::string& GetName() const { return m_name; }
		bool HasShader() const { return m_shader != nullptr; }
		bool HasUniform(const std::string& p_name) const;

		bool IsBlendable() const { return m_blendable; }
		bool HasBackFaceCulling() const { return m_backFaceCulling; }
		bool HasFrontFaceCulling()const { return m_frontFaceCulling; }
		bool HasDepthTest() const { return m_depthTest; }
		bool HasDepthWriting() const { return m_depthWriting; }
		bool HasColorWriting() const { return m_colorWriting; }
		bool IsShadowCaster() const { return m_castShadows; }
		bool IsShadowReceiver() const { return m_receiveShadows; }
		int GetDrawOrder() const { return m_drawOrder; }
		int GetGPUInstances() const { return m_gpuInstances; }

	private:
		void BindProperty(const std::string& p_name, const MaterialPropertyType& p_value, int& p_textureSlot, Texture* p_emptyTexture) const;

		AShader* m_shader = nullptr;

		std::unordered_map<std::string, MaterialProperty> m_properties;

		std::string m_name;

		bool m_blendable = false;
		bool m_backFaceCulling = true;
		bool m_frontFaceCulling= false;
		bool m_depthTest = true;
		bool m_depthWriting = true;
		bool m_colorWriting = true;
		bool m_castShadows = true;
		bool m_receiveShadows = true;

		int m_gpuInstances = 1;
		int m_drawOrder = 1000;
	};
}
