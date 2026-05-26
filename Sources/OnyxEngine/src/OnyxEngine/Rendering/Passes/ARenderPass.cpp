#include "OnyxEngine/Rendering/Passes/ARenderPass.h"

OnyxEngine::Rendering::Passes::ARenderPass::ARenderPass(Renderer& p_renderer) :
m_renderer(p_renderer)
{
}

void OnyxEngine::Rendering::Passes::ARenderPass::SetEnabled(bool p_value)
{
	m_isEnabled = p_value;
}

bool OnyxEngine::Rendering::Passes::ARenderPass::IsEnabled() const
{
	return m_isEnabled;
}
