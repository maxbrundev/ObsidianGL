#pragma once

#include <any>
#include <map>
#include <string>

#include "OnyxEngine/Data/StateMask.h"
#include "OnyxEngine/Resources/AShader.h"
#include "OnyxEngine/Resources/Texture.h"

namespace OnyxEngine::Resources
{
	class Material
	{
	public:
		Material() = default;
		~Material();

		void SetShader(AShader* p_shader);
		void FillUniform();

		void Bind(Texture* p_emptyTexture = nullptr) const;
		void Unbind() const {}

		template<typename T>
		void SetUniform(const std::string& p_name, const T& p_value)
		{
			if (m_uniformsData.find(p_name) != m_uniformsData.end())
			{
				m_uniformsData[p_name] = std::any(p_value);
			}
		}

		template<typename T>
		T GetUniform(const std::string& p_name) const
		{
			auto it = m_uniformsData.find(p_name);

			if (it != m_uniformsData.end())
				return std::any_cast<T>(it->second);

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

	private:
		AShader* m_shader = nullptr;

		std::map<std::string, std::any> m_uniformsData;

		std::string m_name;

		bool m_blendable = false;
		bool m_backFaceCulling = true;
		bool m_frontFaceCulling= false;
		bool m_depthTest = true;
		bool m_depthWriting = true;
		bool m_colorWriting = true;
		bool m_castShadows = true;
		bool m_receiveShadows = true;
	};
}
