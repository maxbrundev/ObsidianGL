#pragma once

#include <array>

#include <glad/glad.h>

#include "OnyxEngine/Rendering/Settings/EAccessSpecifier.h"
#include "OnyxEngine/Rendering/Settings/EBlendingFactor.h"
#include "OnyxEngine/Rendering/Settings/EBlendingEquation.h"
#include "OnyxEngine/Rendering/Settings/EBufferType.h"
#include "OnyxEngine/Rendering/Settings/EClearFlag.h"
#include "OnyxEngine/Rendering/Settings/EComparaisonAlgorithm.h"
#include "OnyxEngine/Rendering/Settings/ECullFace.h"
#include "OnyxEngine/Rendering/Settings/EFramebufferAttachment.h"
#include "OnyxEngine/Rendering/Settings/EFrontFace.h"
#include "OnyxEngine/Rendering/Settings/EInternalFormat.h"
#include "OnyxEngine/Rendering/Settings/EOperation.h"
#include "OnyxEngine/Rendering/Settings/EPixelDataFormat.h"
#include "OnyxEngine/Rendering/Settings/EPixelDataType.h"
#include "OnyxEngine/Rendering/Settings/EPixelFormat.h"
#include "OnyxEngine/Rendering/Settings/EPixelType.h"
#include "OnyxEngine/Rendering/Settings/ERasterizationMode.h"
#include "OnyxEngine/Rendering/Settings/EPrimitiveMode.h"
#include "OnyxEngine/Rendering/Settings/ERenderingCapability.h"
#include "OnyxEngine/Rendering/Settings/EShaderType.h"
#include "OnyxEngine/Rendering/Settings/ETextureFilteringMode.h"
#include "OnyxEngine/Rendering/Settings/ETextureType.h"
#include "OnyxEngine/Rendering/Settings/EUniformType.h"
#include "OnyxEngine/Rendering/Settings/EWrapMode.h"

#include "OnyxEngine/Rendering/Settings/EDataType.h"

#include "OnyxEngine/Rendering/EnumValueTypeTraits.h"

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EClearFlag, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EClearFlag, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EClearFlag::COLOR, GL_COLOR_BUFFER_BIT},
		std::pair{OnyxEngine::Rendering::Settings::EClearFlag::DEPTH, GL_DEPTH_BUFFER_BIT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::ERenderingCapability, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::ERenderingCapability, GLenum>, 10> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::ERenderingCapability::BLEND, GL_BLEND},
		std::pair{OnyxEngine::Rendering::Settings::ERenderingCapability::CULL_FACE, GL_CULL_FACE},
		std::pair{OnyxEngine::Rendering::Settings::ERenderingCapability::DEPTH_TEST, GL_DEPTH_TEST},
		std::pair{OnyxEngine::Rendering::Settings::ERenderingCapability::DITHER, GL_DITHER},
		std::pair{OnyxEngine::Rendering::Settings::ERenderingCapability::MULTISAMPLE, GL_MULTISAMPLE},
		std::pair{OnyxEngine::Rendering::Settings::ERenderingCapability::POLYGON_OFFSET_FILL, GL_POLYGON_OFFSET_FILL},
		std::pair{OnyxEngine::Rendering::Settings::ERenderingCapability::SAMPLE_ALPHA_TO_COVERAGE, GL_SAMPLE_ALPHA_TO_COVERAGE},
		std::pair{OnyxEngine::Rendering::Settings::ERenderingCapability::SAMPLE_COVERAGE, GL_SAMPLE_COVERAGE},
		std::pair{OnyxEngine::Rendering::Settings::ERenderingCapability::SCISSOR_TEST, GL_SCISSOR_TEST},
		std::pair{OnyxEngine::Rendering::Settings::ERenderingCapability::STENCIL_TEST, GL_STENCIL_TEST}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EOperation, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EOperation, GLenum>, 8> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EOperation::ZERO, GL_ZERO},
		std::pair{OnyxEngine::Rendering::Settings::EOperation::KEEP, GL_KEEP},
		std::pair{OnyxEngine::Rendering::Settings::EOperation::REPLACE, GL_REPLACE},
		std::pair{OnyxEngine::Rendering::Settings::EOperation::INCREMENT, GL_INCR},
		std::pair{OnyxEngine::Rendering::Settings::EOperation::INCREMENT_WRAP, GL_INCR_WRAP},
		std::pair{OnyxEngine::Rendering::Settings::EOperation::DECREMENT, GL_DECR},
		std::pair{OnyxEngine::Rendering::Settings::EOperation::DECREMENT_WRAP, GL_DECR_WRAP},
		std::pair{OnyxEngine::Rendering::Settings::EOperation::INVERT, GL_INVERT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EBlendingEquation, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EBlendingEquation, GLenum>, 5> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EBlendingEquation::FUNC_ADD, GL_FUNC_ADD},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingEquation::FUNC_SUBTRACT, GL_FUNC_SUBTRACT},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingEquation::FUNC_REVERSE_SUBTRACT, GL_FUNC_REVERSE_SUBTRACT},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingEquation::MIN, GL_MIN},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingEquation::MAX, GL_MAX}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EPixelDataFormat, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EPixelDataFormat, GLenum>, 10> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataFormat::STENCIL_INDEX, GL_STENCIL_INDEX},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataFormat::DEPTH_COMPONENT, GL_DEPTH_COMPONENT},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataFormat::RED, GL_RED},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataFormat::GREEN, GL_GREEN},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataFormat::BLUE, GL_BLUE},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataFormat::ALPHA, GL_ALPHA},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataFormat::RGB, GL_RGB},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataFormat::BGR, GL_BGR},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataFormat::RGBA, GL_RGBA},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataFormat::BGRA, GL_BGRA}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EPixelDataType, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EPixelDataType, GLenum>, 19> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::BYTE, GL_BYTE},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_BYTE, GL_UNSIGNED_BYTE},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::SHORT, GL_SHORT},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_SHORT, GL_UNSIGNED_SHORT},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::INT, GL_INT},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_INT, GL_UNSIGNED_INT},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::FLOAT, GL_FLOAT},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_BYTE_3_3_2, GL_UNSIGNED_BYTE_3_3_2},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_BYTE_2_3_3_REV, GL_UNSIGNED_BYTE_2_3_3_REV},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_SHORT_5_6_5, GL_UNSIGNED_SHORT_5_6_5},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_SHORT_5_6_5_REV, GL_UNSIGNED_SHORT_5_6_5_REV},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_SHORT_4_4_4_4, GL_UNSIGNED_SHORT_4_4_4_4},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_SHORT_4_4_4_4_REV, GL_UNSIGNED_SHORT_4_4_4_4_REV},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_SHORT_5_5_5_1, GL_UNSIGNED_SHORT_5_5_5_1},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_SHORT_1_5_5_5_REV, GL_UNSIGNED_SHORT_1_5_5_5_REV},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_INT_8_8_8_8, GL_UNSIGNED_INT_8_8_8_8},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_INT_8_8_8_8_REV, GL_UNSIGNED_INT_8_8_8_8_REV},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_INT_10_10_10_2, GL_UNSIGNED_INT_10_10_10_2},
		std::pair{OnyxEngine::Rendering::Settings::EPixelDataType::UNSIGNED_INT_2_10_10_10_REV, GL_UNSIGNED_INT_2_10_10_10_REV}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::ERasterizationMode, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::ERasterizationMode, GLenum>, 3> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::ERasterizationMode::FILL, GL_FILL},
		std::pair{OnyxEngine::Rendering::Settings::ERasterizationMode::LINE, GL_LINE},
		std::pair{OnyxEngine::Rendering::Settings::ERasterizationMode::POINT, GL_POINT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EPrimitiveMode, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EPrimitiveMode, GLenum>, 5> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EPrimitiveMode::LINES, GL_LINES},
		std::pair{OnyxEngine::Rendering::Settings::EPrimitiveMode::POINTS, GL_POINTS},
		std::pair{OnyxEngine::Rendering::Settings::EPrimitiveMode::TRIANGLES, GL_TRIANGLES},
		std::pair{OnyxEngine::Rendering::Settings::EPrimitiveMode::TRIANGLE_STRIP, GL_TRIANGLE_STRIP},
		std::pair{OnyxEngine::Rendering::Settings::EPrimitiveMode::QUADS, GL_TRIANGLES}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::ECullFace, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::ECullFace, GLenum>, 3> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::ECullFace::BACK, GL_BACK},
		std::pair{OnyxEngine::Rendering::Settings::ECullFace::FRONT, GL_FRONT},
		std::pair{OnyxEngine::Rendering::Settings::ECullFace::FRONT_AND_BACK, GL_FRONT_AND_BACK}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EFrontFace, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EFrontFace, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EFrontFace::CCW, GL_CCW},
		std::pair{OnyxEngine::Rendering::Settings::EFrontFace::CW, GL_CW}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EComparaisonAlgorithm, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EComparaisonAlgorithm, GLenum>, 8> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::NEVER, GL_NEVER},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::LESS, GL_LESS},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::EQUAL, GL_EQUAL},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::LESS_EQUAL, GL_LEQUAL},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::GREATER, GL_GREATER},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::NOT_EQUAL, GL_NOTEQUAL},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::GREATER_EQUAL, GL_GEQUAL},
		std::pair{OnyxEngine::Rendering::Settings::EComparaisonAlgorithm::ALWAYS, GL_ALWAYS}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EBlendingFactor, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EBlendingFactor, GLenum>, 11> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ZERO, GL_ZERO},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ONE, GL_ONE},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::SRC_COLOR, GL_SRC_COLOR},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ONE_MINUS_SRC_COLOR, GL_ONE_MINUS_SRC_COLOR},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::SRC_ALPHA, GL_SRC_ALPHA},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ONE_MINUS_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::DST_ALPHA, GL_DST_ALPHA},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ONE_MINUS_DST_ALPHA, GL_ONE_MINUS_DST_ALPHA},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::DST_COLOR, GL_DST_COLOR},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::ONE_MINUS_DST_COLOR, GL_ONE_MINUS_DST_COLOR},
		std::pair{OnyxEngine::Rendering::Settings::EBlendingFactor::SRC_ALPHA_SATURATE, GL_SRC_ALPHA_SATURATE}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::ETextureFilteringMode, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::ETextureFilteringMode, GLenum>, 6> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::NEAREST, GL_NEAREST},
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::LINEAR, GL_LINEAR},
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_NEAREST, GL_NEAREST_MIPMAP_NEAREST},
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::LINEAR_MIPMAP_LINEAR, GL_LINEAR_MIPMAP_LINEAR},
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::LINEAR_MIPMAP_NEAREST, GL_LINEAR_MIPMAP_NEAREST},
		std::pair{OnyxEngine::Rendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_LINEAR, GL_NEAREST_MIPMAP_LINEAR}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EWrapMode, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EWrapMode, GLenum>, 5> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EWrapMode::REPEAT, GL_REPEAT},
		std::pair{OnyxEngine::Rendering::Settings::EWrapMode::CLAMP_TO_EDGE, GL_CLAMP_TO_EDGE},
		std::pair{OnyxEngine::Rendering::Settings::EWrapMode::CLAMP_TO_BORDER, GL_CLAMP_TO_BORDER},
		std::pair{OnyxEngine::Rendering::Settings::EWrapMode::MIRRORED_REPEAT, GL_MIRRORED_REPEAT},
		std::pair{OnyxEngine::Rendering::Settings::EWrapMode::MIRROR_CLAMP_TO_EDGE, GL_MIRROR_CLAMP_TO_EDGE}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EPixelFormat, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EPixelFormat, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EPixelFormat::RGBA8, GL_RGBA},
		std::pair{OnyxEngine::Rendering::Settings::EPixelFormat::DEPTH_COMPONENT, GL_DEPTH_COMPONENT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EBufferType, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EBufferType, GLenum>, 5> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EBufferType::UNKNOWN, static_cast<GLenum>(0)},
		std::pair{OnyxEngine::Rendering::Settings::EBufferType::VERTEX, GL_ARRAY_BUFFER},
		std::pair{OnyxEngine::Rendering::Settings::EBufferType::INDEX, GL_ELEMENT_ARRAY_BUFFER},
		std::pair{OnyxEngine::Rendering::Settings::EBufferType::UNIFORM, GL_UNIFORM_BUFFER},
		std::pair{OnyxEngine::Rendering::Settings::EBufferType::SHADER_STORAGE, GL_SHADER_STORAGE_BUFFER}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EAccessSpecifier, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EAccessSpecifier, GLenum>, 3> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EAccessSpecifier::STATIC_DRAW, GL_STATIC_DRAW},
		std::pair{OnyxEngine::Rendering::Settings::EAccessSpecifier::DYNAMIC_DRAW, GL_DYNAMIC_DRAW},
		std::pair{OnyxEngine::Rendering::Settings::EAccessSpecifier::STREAM_DRAW, GL_STREAM_DRAW}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::ETextureType, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::ETextureType, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::ETextureType::TEXTURE_2D, GL_TEXTURE_2D},
		std::pair{OnyxEngine::Rendering::Settings::ETextureType::TEXTURE_CUBE, GL_TEXTURE_CUBE_MAP}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EShaderType, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EShaderType, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EShaderType::VERTEX, GL_VERTEX_SHADER},
		std::pair{OnyxEngine::Rendering::Settings::EShaderType::FRAGMENT, GL_FRAGMENT_SHADER}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EInternalFormat, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EInternalFormat, GLenum>, 3> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EInternalFormat::RGBA8, GL_RGBA8},
		std::pair{OnyxEngine::Rendering::Settings::EInternalFormat::DEPTH24, GL_DEPTH_COMPONENT24},
		std::pair{OnyxEngine::Rendering::Settings::EInternalFormat::DEPTH24_STENCIL8, GL_DEPTH24_STENCIL8}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EFramebufferAttachment, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EFramebufferAttachment, GLenum>, 4> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EFramebufferAttachment::COLOR, GL_COLOR_ATTACHMENT0},
		std::pair{OnyxEngine::Rendering::Settings::EFramebufferAttachment::DEPTH, GL_DEPTH_ATTACHMENT},
		std::pair{OnyxEngine::Rendering::Settings::EFramebufferAttachment::STENCIL, GL_STENCIL_ATTACHMENT},
		std::pair{OnyxEngine::Rendering::Settings::EFramebufferAttachment::DEPTH_STENCIL, GL_DEPTH_STENCIL_ATTACHMENT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EPixelType, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EPixelType, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EPixelType::UNSIGNED_BYTE, GL_UNSIGNED_BYTE},
		std::pair{OnyxEngine::Rendering::Settings::EPixelType::FLOAT, GL_FLOAT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EUniformType, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EUniformType, GLenum>, 9> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EUniformType::INT, GL_INT},
		std::pair{OnyxEngine::Rendering::Settings::EUniformType::FLOAT, GL_FLOAT},
		std::pair{OnyxEngine::Rendering::Settings::EUniformType::VEC2, GL_FLOAT_VEC2},
		std::pair{OnyxEngine::Rendering::Settings::EUniformType::VEC3, GL_FLOAT_VEC3},
		std::pair{OnyxEngine::Rendering::Settings::EUniformType::VEC4, GL_FLOAT_VEC4},
		std::pair{OnyxEngine::Rendering::Settings::EUniformType::MAT2, GL_FLOAT_MAT2},
		std::pair{OnyxEngine::Rendering::Settings::EUniformType::MAT3, GL_FLOAT_MAT3},
		std::pair{OnyxEngine::Rendering::Settings::EUniformType::MAT4, GL_FLOAT_MAT4},
		std::pair{OnyxEngine::Rendering::Settings::EUniformType::SAMPLER_2D, GL_SAMPLER_2D}
	};
};

template <>
struct EnumValueTypeTraits<OnyxEngine::Rendering::Settings::EDataType, GLenum>
{
	static constexpr std::array<std::pair<OnyxEngine::Rendering::Settings::EDataType, GLenum>, 8> EnumMap =
	{
		std::pair{OnyxEngine::Rendering::Settings::EDataType::BYTE, GL_BYTE},
		std::pair{OnyxEngine::Rendering::Settings::EDataType::UNSIGNED_BYTE, GL_UNSIGNED_BYTE},
		std::pair{OnyxEngine::Rendering::Settings::EDataType::SHORT, GL_SHORT},
		std::pair{OnyxEngine::Rendering::Settings::EDataType::UNSIGNED_SHORT, GL_UNSIGNED_SHORT},
		std::pair{OnyxEngine::Rendering::Settings::EDataType::INT, GL_INT},
		std::pair{OnyxEngine::Rendering::Settings::EDataType::UNSIGNED_INT, GL_UNSIGNED_INT},
		std::pair{OnyxEngine::Rendering::Settings::EDataType::FLOAT, GL_FLOAT},
		std::pair{OnyxEngine::Rendering::Settings::EDataType::DOUBLE, GL_DOUBLE}
	};
};
