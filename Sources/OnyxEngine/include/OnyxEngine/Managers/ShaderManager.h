#pragma once

#include "OnyxEngine/Managers/AResourceManager.h"
#include "OnyxEngine/Resources/AShader.h"
#include "OnyxEngine/Resources/Shader.h"
#include "OnyxEngine/Resources/Loaders/ShaderLoader.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Rendering
{
	class Driver;
}

namespace OnyxEngine::Managers
{
	class ONYXENGINE_API ShaderManager : public AResourceManager<Resources::AShader>
	{
	public:
		ShaderManager(Rendering::Driver& p_driver);
		~ShaderManager() override = default;

		template<Resources::DerivedFromIProgram T>
		Resources::AShader* CreateShader(const std::string& p_id)
		{
			if (auto* existing = GetResource(p_id, false))
				return existing;

			auto* shader = new Resources::Shader<T>(m_driver);

			return RegisterResource(p_id, shader);
		}

		Resources::AShader* CreateShaderFromSource(const std::string& p_id, const std::string& p_vertexSource, const std::string& p_fragmentSource);

	protected:
		Resources::AShader* CreateResource(const std::string& p_path) override;
		void DestroyResource(Resources::AShader* p_resource) override;
		void ReloadResource(Resources::AShader* p_resource, const std::string& p_path) override;

	private:
		Rendering::Driver& m_driver;
	};
}
