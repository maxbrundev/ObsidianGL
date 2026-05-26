#include "ObsidianGL/Programs/ShaderContext.h"

#include "ObsidianGL/Graphics/Texture.h"
#include "ObsidianGL/Graphics/Color.h"

glm::vec4 ObsidianGL::Programs::ShaderContext::SampleTexture(uint8_t p_unit, const glm::vec2& p_uv) const
{
	if (!Textures || p_unit >= TextureCount)
	{
		return glm::vec4(1.0f);
	}

	const Graphics::Texture* texture = Textures[p_unit];

	if (!texture || !texture->Data)
	{
		return glm::vec4(1.0f);
	}

	uint32_t texel = texture->Sample(p_uv.x, p_uv.y);

	float r;
	float g;
	float b;
	float a;

	Graphics::UnpackColorToFloat(texel, r, g, b, a);

	return glm::vec4(r, g, b, a);
}
