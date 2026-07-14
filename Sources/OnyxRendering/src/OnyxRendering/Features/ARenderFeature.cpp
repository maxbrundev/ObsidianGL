#include "OnyxRendering/Features/ARenderFeature.h"

OnyxRendering::Features::ARenderFeature::ARenderFeature(Core::Renderer& p_renderer, std::string p_name) :
Name(std::move(p_name)),
m_renderer(p_renderer)
{
}
