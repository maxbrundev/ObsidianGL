#pragma once

#include <array>

#include <ObsidianGL/Defines/Defines.h>

#include "OnyxRendering/Settings/EAccessSpecifier.h"
#include "OnyxRendering/Settings/EBlendingFactor.h"
#include "OnyxRendering/Settings/EBufferType.h"
#include "OnyxRendering/Settings/EClearFlag.h"
#include "OnyxRendering/Settings/EComparaisonAlgorithm.h"
#include "OnyxRendering/Settings/ECullFace.h"
#include "OnyxRendering/Settings/EFramebufferAttachment.h"
#include "OnyxRendering/Settings/EFrontFace.h"
#include "OnyxRendering/Settings/EInternalFormat.h"
#include "OnyxRendering/Settings/EPixelFormat.h"
#include "OnyxRendering/Settings/EPixelType.h"
#include "OnyxRendering/Settings/ERasterizationMode.h"
#include "OnyxRendering/Settings/EPrimitiveMode.h"
#include "OnyxRendering/Settings/EShaderType.h"
#include "OnyxRendering/Settings/ETextureFilteringMode.h"
#include "OnyxRendering/Settings/ETextureType.h"
#include "OnyxRendering/Settings/EWrapMode.h"

#include "OnyxRendering/EnumValueTypeTraits.h"

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EClearFlag, uint8_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EClearFlag, uint8_t>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EClearFlag::COLOR, static_cast<uint8_t>(OGL_COLOR_BUFFER_BIT)},
		std::pair{OnyxRendering::Settings::EClearFlag::DEPTH, static_cast<uint8_t>(OGL_DEPTH_BUFFER_BIT)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::ERasterizationMode, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::ERasterizationMode, uint16_t>, 3> EnumMap =
	{
		std::pair{OnyxRendering::Settings::ERasterizationMode::FILL, static_cast<uint16_t>(OGL_FILL)},
		std::pair{OnyxRendering::Settings::ERasterizationMode::LINE, static_cast<uint16_t>(OGL_LINE)},
		std::pair{OnyxRendering::Settings::ERasterizationMode::POINT, static_cast<uint16_t>(OGL_POINT)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EPrimitiveMode, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EPrimitiveMode, uint16_t>, 5> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EPrimitiveMode::LINES, static_cast<uint16_t>(OGL_LINES)},
		std::pair{OnyxRendering::Settings::EPrimitiveMode::POINTS, static_cast<uint16_t>(OGL_POINTS)},
		std::pair{OnyxRendering::Settings::EPrimitiveMode::TRIANGLES, static_cast<uint16_t>(OGL_TRIANGLES)},
		std::pair{OnyxRendering::Settings::EPrimitiveMode::TRIANGLE_STRIP, static_cast<uint16_t>(OGL_TRIANGLE_STRIP)},
		std::pair{OnyxRendering::Settings::EPrimitiveMode::QUADS, static_cast<uint16_t>(OGL_QUADS)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::ECullFace, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::ECullFace, uint16_t>, 3> EnumMap =
	{
		std::pair{OnyxRendering::Settings::ECullFace::BACK, static_cast<uint16_t>(OGL_BACK)},
		std::pair{OnyxRendering::Settings::ECullFace::FRONT, static_cast<uint16_t>(OGL_FRONT)},
		std::pair{OnyxRendering::Settings::ECullFace::FRONT_AND_BACK, static_cast<uint16_t>(OGL_FRONT_AND_BACK)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EFrontFace, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EFrontFace, uint16_t>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EFrontFace::CCW, static_cast<uint16_t>(OGL_CCW)},
		std::pair{OnyxRendering::Settings::EFrontFace::CW, static_cast<uint16_t>(OGL_CW)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EComparaisonAlgorithm, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EComparaisonAlgorithm, uint16_t>, 8> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::NEVER, static_cast<uint16_t>(OGL_NEVER)},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::LESS, static_cast<uint16_t>(OGL_LESS)},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::EQUAL, static_cast<uint16_t>(OGL_EQUAL)},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::LESS_EQUAL, static_cast<uint16_t>(OGL_LEQUAL)},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::GREATER, static_cast<uint16_t>(OGL_GREATER)},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::NOT_EQUAL, static_cast<uint16_t>(OGL_NOTEQUAL)},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::GREATER_EQUAL, static_cast<uint16_t>(OGL_GEQUAL)},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::ALWAYS, static_cast<uint16_t>(OGL_ALWAYS)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EBlendingFactor, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EBlendingFactor, uint16_t>, 11> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EBlendingFactor::ZERO, static_cast<uint16_t>(OGL_ZERO)},
		std::pair{OnyxRendering::Settings::EBlendingFactor::ONE, static_cast<uint16_t>(OGL_ONE)},
		std::pair{OnyxRendering::Settings::EBlendingFactor::SRC_COLOR, static_cast<uint16_t>(OGL_SRC_COLOR)},
		std::pair{OnyxRendering::Settings::EBlendingFactor::ONE_MINUS_SRC_COLOR, static_cast<uint16_t>(OGL_ONE_MINUS_SRC_COLOR)},
		std::pair{OnyxRendering::Settings::EBlendingFactor::SRC_ALPHA, static_cast<uint16_t>(OGL_SRC_ALPHA)},
		std::pair{OnyxRendering::Settings::EBlendingFactor::ONE_MINUS_SRC_ALPHA, static_cast<uint16_t>(OGL_ONE_MINUS_SRC_ALPHA)},
		std::pair{OnyxRendering::Settings::EBlendingFactor::DST_ALPHA, static_cast<uint16_t>(OGL_DST_ALPHA)},
		std::pair{OnyxRendering::Settings::EBlendingFactor::ONE_MINUS_DST_ALPHA, static_cast<uint16_t>(OGL_ONE_MINUS_DST_ALPHA)},
		std::pair{OnyxRendering::Settings::EBlendingFactor::DST_COLOR, static_cast<uint16_t>(OGL_DST_COLOR)},
		std::pair{OnyxRendering::Settings::EBlendingFactor::ONE_MINUS_DST_COLOR, static_cast<uint16_t>(OGL_ONE_MINUS_DST_COLOR)},
		std::pair{OnyxRendering::Settings::EBlendingFactor::SRC_ALPHA_SATURATE, static_cast<uint16_t>(OGL_SRC_ALPHA_SATURATE)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::ETextureFilteringMode, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::ETextureFilteringMode, uint16_t>, 6> EnumMap =
	{
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::NEAREST, static_cast<uint16_t>(OGL_NEAREST)},
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::LINEAR, static_cast<uint16_t>(OGL_LINEAR)},
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_NEAREST, static_cast<uint16_t>(OGL_NEAREST_MIPMAP_NEAREST)},
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::LINEAR_MIPMAP_LINEAR, static_cast<uint16_t>(OGL_LINEAR_MIPMAP_LINEAR)},
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::LINEAR_MIPMAP_NEAREST, static_cast<uint16_t>(OGL_LINEAR_MIPMAP_NEAREST)},
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_LINEAR, static_cast<uint16_t>(OGL_NEAREST_MIPMAP_LINEAR)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EWrapMode, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EWrapMode, uint16_t>, 5> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EWrapMode::REPEAT, static_cast<uint16_t>(OGL_REPEAT)},
		std::pair{OnyxRendering::Settings::EWrapMode::CLAMP_TO_EDGE, static_cast<uint16_t>(OGL_CLAMP_TO_EDGE)},
		std::pair{OnyxRendering::Settings::EWrapMode::CLAMP_TO_BORDER, static_cast<uint16_t>(OGL_CLAMP_TO_BORDER)},
		std::pair{OnyxRendering::Settings::EWrapMode::MIRRORED_REPEAT, static_cast<uint16_t>(OGL_MIRRORED_REPEAT)},
		std::pair{OnyxRendering::Settings::EWrapMode::MIRROR_CLAMP_TO_EDGE, static_cast<uint16_t>(OGL_MIRROR_CLAMP_TO_EDGE)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EPixelFormat, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EPixelFormat, uint16_t>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EPixelFormat::RGBA8, static_cast<uint16_t>(OGL_RGBA)},
		std::pair{OnyxRendering::Settings::EPixelFormat::DEPTH_COMPONENT, static_cast<uint16_t>(OGL_DEPTH_COMPONENT)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EBufferType, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EBufferType, uint16_t>, 5> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EBufferType::UNKNOWN, static_cast<uint16_t>(OGL_BUFFER_UNKNOWN)},
		std::pair{OnyxRendering::Settings::EBufferType::VERTEX, static_cast<uint16_t>(OGL_BUFFER_VERTEX)},
		std::pair{OnyxRendering::Settings::EBufferType::INDEX, static_cast<uint16_t>(OGL_BUFFER_INDEX)},
		std::pair{OnyxRendering::Settings::EBufferType::UNIFORM, static_cast<uint16_t>(OGL_BUFFER_UNIFORM)},
		std::pair{OnyxRendering::Settings::EBufferType::SHADER_STORAGE, static_cast<uint16_t>(OGL_BUFFER_SHADER_STORAGE)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EAccessSpecifier, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EAccessSpecifier, uint16_t>, 3> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EAccessSpecifier::STATIC_DRAW, static_cast<uint16_t>(OGL_STATIC_DRAW)},
		std::pair{OnyxRendering::Settings::EAccessSpecifier::DYNAMIC_DRAW, static_cast<uint16_t>(OGL_DYNAMIC_DRAW)},
		std::pair{OnyxRendering::Settings::EAccessSpecifier::STREAM_DRAW, static_cast<uint16_t>(OGL_STREAM_DRAW)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::ETextureType, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::ETextureType, uint16_t>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::ETextureType::TEXTURE_2D, static_cast<uint16_t>(OGL_TEXTURE_2D)},
		std::pair{OnyxRendering::Settings::ETextureType::TEXTURE_CUBE, static_cast<uint16_t>(OGL_TEXTURE_CUBE_MAP)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EShaderType, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EShaderType, uint16_t>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EShaderType::VERTEX, static_cast<uint16_t>(OGL_VERTEX_SHADER)},
		std::pair{OnyxRendering::Settings::EShaderType::FRAGMENT, static_cast<uint16_t>(OGL_FRAGMENT_SHADER)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EInternalFormat, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EInternalFormat, uint16_t>, 3> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EInternalFormat::RGBA8, static_cast<uint16_t>(OGL_RGBA8)},
		std::pair{OnyxRendering::Settings::EInternalFormat::DEPTH24, static_cast<uint16_t>(OGL_DEPTH24)},
		std::pair{OnyxRendering::Settings::EInternalFormat::DEPTH24_STENCIL8, static_cast<uint16_t>(OGL_DEPTH24_STENCIL8)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EFramebufferAttachment, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EFramebufferAttachment, uint16_t>, 4> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EFramebufferAttachment::COLOR, static_cast<uint16_t>(OGL_COLOR_ATTACHMENT0)},
		std::pair{OnyxRendering::Settings::EFramebufferAttachment::DEPTH, static_cast<uint16_t>(OGL_DEPTH_ATTACHMENT)},
		std::pair{OnyxRendering::Settings::EFramebufferAttachment::STENCIL, static_cast<uint16_t>(OGL_STENCIL_ATTACHMENT)},
		std::pair{OnyxRendering::Settings::EFramebufferAttachment::DEPTH_STENCIL, static_cast<uint16_t>(OGL_DEPTH_STENCIL_ATTACHMENT)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EPixelType, uint16_t>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EPixelType, uint16_t>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EPixelType::UNSIGNED_BYTE, static_cast<uint16_t>(OGL_UNSIGNED_BYTE)},
		std::pair{OnyxRendering::Settings::EPixelType::FLOAT, static_cast<uint16_t>(OGL_FLOAT_TYPE)}
	};
};

