#pragma once

#include "OnyxCore/Managers/AResourceManager.h"
#include "OnyxRendering/Resources/AShader.h"
#include "OnyxRendering/Resources/Shader.h"
#include "OnyxRendering/Resources/Loaders/ShaderLoader.h"

namespace OnyxRendering
{
	class Driver;
}

namespace OnyxCore::Managers
{
	class ShaderManager : public AResourceManager<OnyxRendering::Resources::AShader>
	{
	public:
		ShaderManager(OnyxRendering::Driver& p_driver);
		~ShaderManager() override = default;

		template<OnyxRendering::Resources::DerivedFromIProgram T>
		OnyxRendering::Resources::AShader* CreateShader(const std::string& p_id)
		{
			if (auto* existing = GetResource(p_id, false))
				return existing;

			auto* shader = new OnyxRendering::Resources::Shader<T>(m_driver);

			return RegisterResource(p_id, shader);
		}

		OnyxRendering::Resources::AShader* CreateShaderFromSource(const std::string& p_id, const std::string& p_vertexSource, const std::string& p_fragmentSource);

	protected:
		OnyxRendering::Resources::AShader* CreateResource(const std::string& p_path) override;
		void DestroyResource(OnyxRendering::Resources::AShader* p_resource) override;
		void ReloadResource(OnyxRendering::Resources::AShader* p_resource, const std::string& p_path) override;

	private:
		OnyxRendering::Driver& m_driver;
	};
}
