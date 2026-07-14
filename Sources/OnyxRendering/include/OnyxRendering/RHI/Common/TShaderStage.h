#pragma once

#include <cstdint>
#include <string>

#include "OnyxRendering/RHI/EBackendType.h"
#include "OnyxRendering/Settings/EShaderType.h"
#include "OnyxRendering/Settings/ShaderCompilationResult.h"

namespace OnyxRendering::RHI
{
	template<EBackendType Backend, class Context>
	class TShaderStage final
	{
	public:
		TShaderStage(OnyxRendering::Settings::EShaderType p_type);
		~TShaderStage();

		void Upload(const std::string& p_source) const;

		OnyxRendering::Settings::ShaderCompilationResult Compile() const;

		uint32_t GetID() const;

	private:
		Context m_context;
	};
}
