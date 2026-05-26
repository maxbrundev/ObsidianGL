#pragma once

#include <array>

#include <ObsidianGL/Defines/Defines.h>

#include "OnyxEngine/Rendering/Settings/EAccessSpecifier.h"
#include "OnyxEngine/Rendering/Settings/EBlendingFactor.h"
#include "OnyxEngine/Rendering/Settings/EBufferType.h"
#include "OnyxEngine/Rendering/Settings/EClearFlag.h"
#include "OnyxEngine/Rendering/Settings/EComparaisonAlgorithm.h"
#include "OnyxEngine/Rendering/Settings/ECullFace.h"
#include "OnyxEngine/Rendering/Settings/EFramebufferAttachment.h"
#include "OnyxEngine/Rendering/Settings/EFrontFace.h"
#include "OnyxEngine/Rendering/Settings/EInternalFormat.h"
#include "OnyxEngine/Rendering/Settings/EPixelFormat.h"
#include "OnyxEngine/Rendering/Settings/EPixelType.h"
#include "OnyxEngine/Rendering/Settings/ERasterizationMode.h"
#include "OnyxEngine/Rendering/Settings/EPrimitiveMode.h"
#include "OnyxEngine/Rendering/Settings/EShaderType.h"
#include "OnyxEngine/Rendering/Settings/ETextureFilteringMode.h"
#include "OnyxEngine/Rendering/Settings/ETextureType.h"
#include "OnyxEngine/Rendering/Settings/EWrapMode.h"

#include "OnyxEngine/Rendering/EnumValueTypeTraits.h"

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EClearFlag, uint8_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EClearFlag, uint8_t>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EClearFlag::COLOR, static_cast<uint8_t>(OGL_COLOR_BUFFER_BIT)},
		std::pair{OnyxEngine::Rendering::Settings::EClearFlag::DEPTH, static_cast<uint8_t>(OGL_DEPTH_BUFFER_BIT)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::ERasterizationMode, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::ERasterizationMode, uint16_t>, 3> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::ERasterizationMode::FILL, static_cast<uint16_t>(OGL_FILL)},
		std::pair{OnyxEngine::Rendering::Settings::ERasterizationMode::LINE, static_cast<uint16_t>(OGL_LINE)},
		std::pair{OnyxEngine::Rendering::Settings::ERasterizationMode::POINT, static_cast<uint16_t>(OGL_POINT)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EPrimitiveMode, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EPrimitiveMode, uint16_t>, 5> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EPrimitiveMode::LINES, static_cast<uint16_t>(OGL_LINES)},
		std::pair{OnyxEngine::Rendering::Settings::EPrimitiveMode::POINTS, static_cast<uint16_t>(OGL_POINTS)},
		std::pair{OnyxEngine::Rendering::Settings::EPrimitiveMode::TRIANGLES, static_cast<uint16_t>(OGL_TRIANGLES)},
		std::pair{OnyxEngine::Rendering::Settings::EPrimitiveMode::TRIANGLE_STRIP, static_cast<uint16_t>(OGL_TRIANGLE_STRIP)},
		std::pair{OnyxEngine::Rendering::Settings::EPrimitiveMode::QUADS, static_cast<uint16_t>(OGL_QUADS)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::ECullFace, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::ECullFace, uint16_t>, 3> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::ECullFace::BACK, static_cast<uint16_t>(OGL_BACK)},
		std::pair{OnyxEngine::Rendering::Settings::ECullFace::FRONT, static_cast<uint16_t>(OGL_FRONT)},
		std::pair{OnyxEngine::Rendering::Settings::ECullFace::FRONT_AND_BACK, static_cast<uint16_t>(OGL_FRONT_AND_BACK)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EFrontFace, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EFrontFace, uint16_t>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EFrontFace::CCW, static_cast<uint16_t>(OGL_CCW)},
		std::pair{OnyxEngine::Rendering::Settings::EFrontFace::CW, static_cast<uint16_t>(OGL_CW)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EComparaisonAlgorithm, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EComparaisonAlgorithm, uint16_t>, 8> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::NEVER, static_cast<uint16_t>(OGL_NEVER)},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::LESS, static_cast<uint16_t>(OGL_LESS)},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::EQUAL, static_cast<uint16_t>(OGL_EQUAL)},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::LESS_EQUAL, static_cast<uint16_t>(OGL_LEQUAL)},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::GREATER, static_cast<uint16_t>(OGL_GREATER)},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::NOT_EQUAL, static_cast<uint16_t>(OGL_NOTEQUAL)},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::GREATER_EQUAL, static_cast<uint16_t>(OGL_GEQUAL)},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::ALWAYS, static_cast<uint16_t>(OGL_ALWAYS)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EBlendingFactor, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EBlendingFactor, uint16_t>, 11> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ZERO, static_cast<uint16_t>(OGL_ZERO)},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ONE, static_cast<uint16_t>(OGL_ONE)},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::SRC_COLOR, static_cast<uint16_t>(OGL_SRC_COLOR)},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ONE_MINUS_SRC_COLOR, static_cast<uint16_t>(OGL_ONE_MINUS_SRC_COLOR)},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::SRC_ALPHA, static_cast<uint16_t>(OGL_SRC_ALPHA)},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ONE_MINUS_SRC_ALPHA, static_cast<uint16_t>(OGL_ONE_MINUS_SRC_ALPHA)},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::DST_ALPHA, static_cast<uint16_t>(OGL_DST_ALPHA)},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ONE_MINUS_DST_ALPHA, static_cast<uint16_t>(OGL_ONE_MINUS_DST_ALPHA)},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::DST_COLOR, static_cast<uint16_t>(OGL_DST_COLOR)},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ONE_MINUS_DST_COLOR, static_cast<uint16_t>(OGL_ONE_MINUS_DST_COLOR)},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::SRC_ALPHA_SATURATE, static_cast<uint16_t>(OGL_SRC_ALPHA_SATURATE)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::ETextureFilteringMode, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::ETextureFilteringMode, uint16_t>, 6> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::NEAREST, static_cast<uint16_t>(OGL_NEAREST)},
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::LINEAR, static_cast<uint16_t>(OGL_LINEAR)},
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_NEAREST, static_cast<uint16_t>(OGL_NEAREST_MIPMAP_NEAREST)},
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::LINEAR_MIPMAP_LINEAR, static_cast<uint16_t>(OGL_LINEAR_MIPMAP_LINEAR)},
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::LINEAR_MIPMAP_NEAREST, static_cast<uint16_t>(OGL_LINEAR_MIPMAP_NEAREST)},
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_LINEAR, static_cast<uint16_t>(OGL_NEAREST_MIPMAP_LINEAR)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EWrapMode, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EWrapMode, uint16_t>, 5> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EWrapMode::REPEAT, static_cast<uint16_t>(OGL_REPEAT)},
		std::pair{OnyxEngine::Rendering::Settings::EWrapMode::CLAMP_TO_EDGE, static_cast<uint16_t>(OGL_CLAMP_TO_EDGE)},
		std::pair{OnyxEngine::Rendering::Settings::EWrapMode::CLAMP_TO_BORDER, static_cast<uint16_t>(OGL_CLAMP_TO_BORDER)},
		std::pair{OnyxEngine::Rendering::Settings::EWrapMode::MIRRORED_REPEAT, static_cast<uint16_t>(OGL_MIRRORED_REPEAT)},
		std::pair{OnyxEngine::Rendering::Settings::EWrapMode::MIRROR_CLAMP_TO_EDGE, static_cast<uint16_t>(OGL_MIRROR_CLAMP_TO_EDGE)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EPixelFormat, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EPixelFormat, uint16_t>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EPixelFormat::RGBA8, static_cast<uint16_t>(OGL_RGBA)},
		std::pair{OnyxEngine::Rendering::Settings::EPixelFormat::DEPTH_COMPONENT, static_cast<uint16_t>(OGL_DEPTH_COMPONENT)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EBufferType, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EBufferType, uint16_t>, 5> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EBufferType::UNKNOWN, static_cast<uint16_t>(OGL_BUFFER_UNKNOWN)},
		std::pair{OnyxEngine::Rendering::Settings::EBufferType::VERTEX, static_cast<uint16_t>(OGL_BUFFER_VERTEX)},
		std::pair{OnyxEngine::Rendering::Settings::EBufferType::INDEX, static_cast<uint16_t>(OGL_BUFFER_INDEX)},
		std::pair{OnyxEngine::Rendering::Settings::EBufferType::UNIFORM, static_cast<uint16_t>(OGL_BUFFER_UNIFORM)},
		std::pair{OnyxEngine::Rendering::Settings::EBufferType::SHADER_STORAGE, static_cast<uint16_t>(OGL_BUFFER_SHADER_STORAGE)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EAccessSpecifier, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EAccessSpecifier, uint16_t>, 3> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EAccessSpecifier::STATIC_DRAW, static_cast<uint16_t>(OGL_STATIC_DRAW)},
		std::pair{OnyxEngine::Rendering::Settings::EAccessSpecifier::DYNAMIC_DRAW, static_cast<uint16_t>(OGL_DYNAMIC_DRAW)},
		std::pair{OnyxEngine::Rendering::Settings::EAccessSpecifier::STREAM_DRAW, static_cast<uint16_t>(OGL_STREAM_DRAW)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::ETextureType, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::ETextureType, uint16_t>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::ETextureType::TEXTURE_2D, static_cast<uint16_t>(OGL_TEXTURE_2D)},
		std::pair{OnyxEngine::Rendering::Settings::ETextureType::TEXTURE_CUBE, static_cast<uint16_t>(OGL_TEXTURE_CUBE_MAP)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EShaderType, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EShaderType, uint16_t>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EShaderType::VERTEX, static_cast<uint16_t>(OGL_VERTEX_SHADER)},
		std::pair{OnyxEngine::Rendering::Settings::EShaderType::FRAGMENT, static_cast<uint16_t>(OGL_FRAGMENT_SHADER)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EInternalFormat, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EInternalFormat, uint16_t>, 3> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EInternalFormat::RGBA8, static_cast<uint16_t>(OGL_RGBA8)},
		std::pair{OnyxEngine::Rendering::Settings::EInternalFormat::DEPTH24, static_cast<uint16_t>(OGL_DEPTH24)},
		std::pair{OnyxEngine::Rendering::Settings::EInternalFormat::DEPTH24_STENCIL8, static_cast<uint16_t>(OGL_DEPTH24_STENCIL8)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EFramebufferAttachment, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EFramebufferAttachment, uint16_t>, 4> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EFramebufferAttachment::COLOR, static_cast<uint16_t>(OGL_COLOR_ATTACHMENT0)},
		std::pair{OnyxEngine::Rendering::Settings::EFramebufferAttachment::DEPTH, static_cast<uint16_t>(OGL_DEPTH_ATTACHMENT)},
		std::pair{OnyxEngine::Rendering::Settings::EFramebufferAttachment::STENCIL, static_cast<uint16_t>(OGL_STENCIL_ATTACHMENT)},
		std::pair{OnyxEngine::Rendering::Settings::EFramebufferAttachment::DEPTH_STENCIL, static_cast<uint16_t>(OGL_DEPTH_STENCIL_ATTACHMENT)}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EPixelType, uint16_t>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EPixelType, uint16_t>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EPixelType::UNSIGNED_BYTE, static_cast<uint16_t>(OGL_UNSIGNED_BYTE)},
		std::pair{OnyxEngine::Rendering::Settings::EPixelType::FLOAT, static_cast<uint16_t>(OGL_FLOAT_TYPE)}
	};
};

