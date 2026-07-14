#include "OnyxRendering/Core/ARenderPass.h"

OnyxRendering::Core::ARenderPass::ARenderPass(Renderer& p_renderer) :
m_renderer(p_renderer)
{
}

void OnyxRendering::Core::ARenderPass::SetEnabled(bool p_value)
{
	m_isEnabled = p_value;
}

bool OnyxRendering::Core::ARenderPass::IsEnabled() const
{
	return m_isEnabled;
}
