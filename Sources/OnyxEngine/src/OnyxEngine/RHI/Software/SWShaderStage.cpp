#include "OnyxEngine/RHI/Software/SWShaderStage.h"
#include "OnyxEngine/Rendering/ObsidianGLBindings.h"
#include "OnyxEngine/Tools/Utils/Enum.h"

template<>
OnyxEngine::RHI::SWShaderStage::TShaderStage(Rendering::Settings::EShaderType p_type) : m_context{ .Type = p_type }
{
}

template<>
OnyxEngine::RHI::SWShaderStage::~TShaderStage()
{
}

template<>
void OnyxEngine::RHI::SWShaderStage::Upload(const std::string& p_source) const
{
}

template<>
OnyxEngine::Rendering::Settings::ShaderCompilationResult OnyxEngine::RHI::SWShaderStage::Compile() const
{
	return Rendering::Settings::ShaderCompilationResult{ .Success = true, .Log = {} };
}

template<>
uint32_t OnyxEngine::RHI::SWShaderStage::GetID() const
{
	return 0;
}
