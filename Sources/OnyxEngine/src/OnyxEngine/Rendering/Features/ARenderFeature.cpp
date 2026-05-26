#include "OnyxEngine/Rendering/Features/ARenderFeature.h"

OnyxEngine::Rendering::Features::ARenderFeature::ARenderFeature(Renderer& p_renderer, std::string p_name) :
Name(std::move(p_name)),
m_renderer(p_renderer)
{
}

void OnyxEngine::Rendering::Features::ARenderFeature::SetEnabled(bool p_value)
{
	m_isEnabled = p_value;
}

bool OnyxEngine::Rendering::Features::ARenderFeature::IsEnabled() const
{
	return m_isEnabled;
}
