#include "OnyxRendering/RHI/Software/SWShaderStage.h"
#include "OnyxRendering/ObsidianGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::SWShaderStage::TShaderStage(OnyxRendering::Settings::EShaderType p_type) : m_context{ .Type = p_type }
{
}

template<>
OnyxRendering::RHI::SWShaderStage::~TShaderStage()
{
}

template<>
void OnyxRendering::RHI::SWShaderStage::Upload(const std::string& p_source) const
{
}

template<>
OnyxRendering::Settings::ShaderCompilationResult OnyxRendering::RHI::SWShaderStage::Compile() const
{
	return OnyxRendering::Settings::ShaderCompilationResult{ .Success = true, .Log = {} };
}

template<>
uint32_t OnyxRendering::RHI::SWShaderStage::GetID() const
{
	return 0;
}
