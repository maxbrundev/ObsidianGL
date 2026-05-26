#pragma once

#include <cstdint>
#include <string>

#include "OnyxEngine/RHI/EBackendType.h"
#include "OnyxEngine/Rendering/Settings/EShaderType.h"
#include "OnyxEngine/Rendering/Settings/ShaderCompilationResult.h"

namespace OnyxEngine::RHI
{
	template<EBackendType Backend, class Context>
	class TShaderStage final
	{
	public:
		TShaderStage(Rendering::Settings::EShaderType p_type);
		~TShaderStage();

		void Upload(const std::string& p_source) const;

		Rendering::Settings::ShaderCompilationResult Compile() const;

		uint32_t GetID() const;

	private:
		Context m_context;
	};
}
