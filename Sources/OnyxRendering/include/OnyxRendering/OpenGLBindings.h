#pragma once

#include <array>

#include <glad/glad.h>

#include "OnyxRendering/Settings/EAccessSpecifier.h"
#include "OnyxRendering/Settings/EBlendingFactor.h"
#include "OnyxRendering/Settings/EBlendingEquation.h"
#include "OnyxRendering/Settings/EBufferType.h"
#include "OnyxRendering/Settings/EClearFlag.h"
#include "OnyxRendering/Settings/EComparaisonAlgorithm.h"
#include "OnyxRendering/Settings/ECullFace.h"
#include "OnyxRendering/Settings/EFramebufferAttachment.h"
#include "OnyxRendering/Settings/EFrontFace.h"
#include "OnyxRendering/Settings/EInternalFormat.h"
#include "OnyxRendering/Settings/EOperation.h"
#include "OnyxRendering/Settings/EPixelDataFormat.h"
#include "OnyxRendering/Settings/EPixelDataType.h"
#include "OnyxRendering/Settings/EPixelFormat.h"
#include "OnyxRendering/Settings/EPixelType.h"
#include "OnyxRendering/Settings/ERasterizationMode.h"
#include "OnyxRendering/Settings/EPrimitiveMode.h"
#include "OnyxRendering/Settings/ERenderingCapability.h"
#include "OnyxRendering/Settings/EShaderType.h"
#include "OnyxRendering/Settings/ETextureFilteringMode.h"
#include "OnyxRendering/Settings/ETextureType.h"
#include "OnyxRendering/Settings/EUniformType.h"
#include "OnyxRendering/Settings/EWrapMode.h"

#include "OnyxRendering/Settings/EDataType.h"

#include "OnyxRendering/EnumValueTypeTraits.h"

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EClearFlag, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EClearFlag, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EClearFlag::COLOR, GL_COLOR_BUFFER_BIT},
		std::pair{OnyxRendering::Settings::EClearFlag::DEPTH, GL_DEPTH_BUFFER_BIT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::ERenderingCapability, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::ERenderingCapability, GLenum>, 10> EnumMap =
	{
		std::pair{OnyxRendering::Settings::ERenderingCapability::BLEND, GL_BLEND},
		std::pair{OnyxRendering::Settings::ERenderingCapability::CULL_FACE, GL_CULL_FACE},
		std::pair{OnyxRendering::Settings::ERenderingCapability::DEPTH_TEST, GL_DEPTH_TEST},
		std::pair{OnyxRendering::Settings::ERenderingCapability::DITHER, GL_DITHER},
		std::pair{OnyxRendering::Settings::ERenderingCapability::MULTISAMPLE, GL_MULTISAMPLE},
		std::pair{OnyxRendering::Settings::ERenderingCapability::POLYGON_OFFSET_FILL, GL_POLYGON_OFFSET_FILL},
		std::pair{OnyxRendering::Settings::ERenderingCapability::SAMPLE_ALPHA_TO_COVERAGE, GL_SAMPLE_ALPHA_TO_COVERAGE},
		std::pair{OnyxRendering::Settings::ERenderingCapability::SAMPLE_COVERAGE, GL_SAMPLE_COVERAGE},
		std::pair{OnyxRendering::Settings::ERenderingCapability::SCISSOR_TEST, GL_SCISSOR_TEST},
		std::pair{OnyxRendering::Settings::ERenderingCapability::STENCIL_TEST, GL_STENCIL_TEST}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EOperation, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EOperation, GLenum>, 8> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EOperation::ZERO, GL_ZERO},
		std::pair{OnyxRendering::Settings::EOperation::KEEP, GL_KEEP},
		std::pair{OnyxRendering::Settings::EOperation::REPLACE, GL_REPLACE},
		std::pair{OnyxRendering::Settings::EOperation::INCREMENT, GL_INCR},
		std::pair{OnyxRendering::Settings::EOperation::INCREMENT_WRAP, GL_INCR_WRAP},
		std::pair{OnyxRendering::Settings::EOperation::DECREMENT, GL_DECR},
		std::pair{OnyxRendering::Settings::EOperation::DECREMENT_WRAP, GL_DECR_WRAP},
		std::pair{OnyxRendering::Settings::EOperation::INVERT, GL_INVERT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EBlendingEquation, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EBlendingEquation, GLenum>, 5> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EBlendingEquation::FUNC_ADD, GL_FUNC_ADD},
		std::pair{OnyxRendering::Settings::EBlendingEquation::FUNC_SUBTRACT, GL_FUNC_SUBTRACT},
		std::pair{OnyxRendering::Settings::EBlendingEquation::FUNC_REVERSE_SUBTRACT, GL_FUNC_REVERSE_SUBTRACT},
		std::pair{OnyxRendering::Settings::EBlendingEquation::MIN, GL_MIN},
		std::pair{OnyxRendering::Settings::EBlendingEquation::MAX, GL_MAX}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EPixelDataFormat, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EPixelDataFormat, GLenum>, 10> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EPixelDataFormat::STENCIL_INDEX, GL_STENCIL_INDEX},
		std::pair{OnyxRendering::Settings::EPixelDataFormat::DEPTH_COMPONENT, GL_DEPTH_COMPONENT},
		std::pair{OnyxRendering::Settings::EPixelDataFormat::RED, GL_RED},
		std::pair{OnyxRendering::Settings::EPixelDataFormat::GREEN, GL_GREEN},
		std::pair{OnyxRendering::Settings::EPixelDataFormat::BLUE, GL_BLUE},
		std::pair{OnyxRendering::Settings::EPixelDataFormat::ALPHA, GL_ALPHA},
		std::pair{OnyxRendering::Settings::EPixelDataFormat::RGB, GL_RGB},
		std::pair{OnyxRendering::Settings::EPixelDataFormat::BGR, GL_BGR},
		std::pair{OnyxRendering::Settings::EPixelDataFormat::RGBA, GL_RGBA},
		std::pair{OnyxRendering::Settings::EPixelDataFormat::BGRA, GL_BGRA}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EPixelDataType, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EPixelDataType, GLenum>, 19> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EPixelDataType::BYTE, GL_BYTE},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_BYTE, GL_UNSIGNED_BYTE},
		std::pair{OnyxRendering::Settings::EPixelDataType::SHORT, GL_SHORT},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_SHORT, GL_UNSIGNED_SHORT},
		std::pair{OnyxRendering::Settings::EPixelDataType::INT, GL_INT},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_INT, GL_UNSIGNED_INT},
		std::pair{OnyxRendering::Settings::EPixelDataType::FLOAT, GL_FLOAT},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_BYTE_3_3_2, GL_UNSIGNED_BYTE_3_3_2},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_BYTE_2_3_3_REV, GL_UNSIGNED_BYTE_2_3_3_REV},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_SHORT_5_6_5, GL_UNSIGNED_SHORT_5_6_5},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_SHORT_5_6_5_REV, GL_UNSIGNED_SHORT_5_6_5_REV},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_SHORT_4_4_4_4, GL_UNSIGNED_SHORT_4_4_4_4},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_SHORT_4_4_4_4_REV, GL_UNSIGNED_SHORT_4_4_4_4_REV},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_SHORT_5_5_5_1, GL_UNSIGNED_SHORT_5_5_5_1},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_SHORT_1_5_5_5_REV, GL_UNSIGNED_SHORT_1_5_5_5_REV},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_INT_8_8_8_8, GL_UNSIGNED_INT_8_8_8_8},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_INT_8_8_8_8_REV, GL_UNSIGNED_INT_8_8_8_8_REV},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_INT_10_10_10_2, GL_UNSIGNED_INT_10_10_10_2},
		std::pair{OnyxRendering::Settings::EPixelDataType::UNSIGNED_INT_2_10_10_10_REV, GL_UNSIGNED_INT_2_10_10_10_REV}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::ERasterizationMode, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::ERasterizationMode, GLenum>, 3> EnumMap =
	{
		std::pair{OnyxRendering::Settings::ERasterizationMode::FILL, GL_FILL},
		std::pair{OnyxRendering::Settings::ERasterizationMode::LINE, GL_LINE},
		std::pair{OnyxRendering::Settings::ERasterizationMode::POINT, GL_POINT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EPrimitiveMode, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EPrimitiveMode, GLenum>, 5> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EPrimitiveMode::LINES, GL_LINES},
		std::pair{OnyxRendering::Settings::EPrimitiveMode::POINTS, GL_POINTS},
		std::pair{OnyxRendering::Settings::EPrimitiveMode::TRIANGLES, GL_TRIANGLES},
		std::pair{OnyxRendering::Settings::EPrimitiveMode::TRIANGLE_STRIP, GL_TRIANGLE_STRIP},
		std::pair{OnyxRendering::Settings::EPrimitiveMode::QUADS, GL_TRIANGLES}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::ECullFace, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::ECullFace, GLenum>, 3> EnumMap =
	{
		std::pair{OnyxRendering::Settings::ECullFace::BACK, GL_BACK},
		std::pair{OnyxRendering::Settings::ECullFace::FRONT, GL_FRONT},
		std::pair{OnyxRendering::Settings::ECullFace::FRONT_AND_BACK, GL_FRONT_AND_BACK}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EFrontFace, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EFrontFace, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EFrontFace::CCW, GL_CCW},
		std::pair{OnyxRendering::Settings::EFrontFace::CW, GL_CW}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EComparaisonAlgorithm, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EComparaisonAlgorithm, GLenum>, 8> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::NEVER, GL_NEVER},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::LESS, GL_LESS},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::EQUAL, GL_EQUAL},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::LESS_EQUAL, GL_LEQUAL},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::GREATER, GL_GREATER},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::NOT_EQUAL, GL_NOTEQUAL},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::GREATER_EQUAL, GL_GEQUAL},
		std::pair{OnyxRendering::Settings::EComparaisonAlgorithm::ALWAYS, GL_ALWAYS}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EBlendingFactor, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EBlendingFactor, GLenum>, 11> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EBlendingFactor::ZERO, GL_ZERO},
		std::pair{OnyxRendering::Settings::EBlendingFactor::ONE, GL_ONE},
		std::pair{OnyxRendering::Settings::EBlendingFactor::SRC_COLOR, GL_SRC_COLOR},
		std::pair{OnyxRendering::Settings::EBlendingFactor::ONE_MINUS_SRC_COLOR, GL_ONE_MINUS_SRC_COLOR},
		std::pair{OnyxRendering::Settings::EBlendingFactor::SRC_ALPHA, GL_SRC_ALPHA},
		std::pair{OnyxRendering::Settings::EBlendingFactor::ONE_MINUS_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA},
		std::pair{OnyxRendering::Settings::EBlendingFactor::DST_ALPHA, GL_DST_ALPHA},
		std::pair{OnyxRendering::Settings::EBlendingFactor::ONE_MINUS_DST_ALPHA, GL_ONE_MINUS_DST_ALPHA},
		std::pair{OnyxRendering::Settings::EBlendingFactor::DST_COLOR, GL_DST_COLOR},
		std::pair{OnyxRendering::Settings::EBlendingFactor::ONE_MINUS_DST_COLOR, GL_ONE_MINUS_DST_COLOR},
		std::pair{OnyxRendering::Settings::EBlendingFactor::SRC_ALPHA_SATURATE, GL_SRC_ALPHA_SATURATE}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::ETextureFilteringMode, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::ETextureFilteringMode, GLenum>, 6> EnumMap =
	{
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::NEAREST, GL_NEAREST},
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::LINEAR, GL_LINEAR},
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_NEAREST, GL_NEAREST_MIPMAP_NEAREST},
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::LINEAR_MIPMAP_LINEAR, GL_LINEAR_MIPMAP_LINEAR},
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::LINEAR_MIPMAP_NEAREST, GL_LINEAR_MIPMAP_NEAREST},
		std::pair{OnyxRendering::Settings::ETextureFilteringMode::NEAREST_MIPMAP_LINEAR, GL_NEAREST_MIPMAP_LINEAR}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EWrapMode, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EWrapMode, GLenum>, 5> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EWrapMode::REPEAT, GL_REPEAT},
		std::pair{OnyxRendering::Settings::EWrapMode::CLAMP_TO_EDGE, GL_CLAMP_TO_EDGE},
		std::pair{OnyxRendering::Settings::EWrapMode::CLAMP_TO_BORDER, GL_CLAMP_TO_BORDER},
		std::pair{OnyxRendering::Settings::EWrapMode::MIRRORED_REPEAT, GL_MIRRORED_REPEAT},
		std::pair{OnyxRendering::Settings::EWrapMode::MIRROR_CLAMP_TO_EDGE, GL_MIRROR_CLAMP_TO_EDGE}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EPixelFormat, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EPixelFormat, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EPixelFormat::RGBA8, GL_RGBA},
		std::pair{OnyxRendering::Settings::EPixelFormat::DEPTH_COMPONENT, GL_DEPTH_COMPONENT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EBufferType, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EBufferType, GLenum>, 5> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EBufferType::UNKNOWN, static_cast<GLenum>(0)},
		std::pair{OnyxRendering::Settings::EBufferType::VERTEX, GL_ARRAY_BUFFER},
		std::pair{OnyxRendering::Settings::EBufferType::INDEX, GL_ELEMENT_ARRAY_BUFFER},
		std::pair{OnyxRendering::Settings::EBufferType::UNIFORM, GL_UNIFORM_BUFFER},
		std::pair{OnyxRendering::Settings::EBufferType::SHADER_STORAGE, GL_SHADER_STORAGE_BUFFER}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EAccessSpecifier, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EAccessSpecifier, GLenum>, 3> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EAccessSpecifier::STATIC_DRAW, GL_STATIC_DRAW},
		std::pair{OnyxRendering::Settings::EAccessSpecifier::DYNAMIC_DRAW, GL_DYNAMIC_DRAW},
		std::pair{OnyxRendering::Settings::EAccessSpecifier::STREAM_DRAW, GL_STREAM_DRAW}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::ETextureType, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::ETextureType, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::ETextureType::TEXTURE_2D, GL_TEXTURE_2D},
		std::pair{OnyxRendering::Settings::ETextureType::TEXTURE_CUBE, GL_TEXTURE_CUBE_MAP}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EShaderType, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EShaderType, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EShaderType::VERTEX, GL_VERTEX_SHADER},
		std::pair{OnyxRendering::Settings::EShaderType::FRAGMENT, GL_FRAGMENT_SHADER}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EInternalFormat, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EInternalFormat, GLenum>, 3> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EInternalFormat::RGBA8, GL_RGBA8},
		std::pair{OnyxRendering::Settings::EInternalFormat::DEPTH24, GL_DEPTH_COMPONENT24},
		std::pair{OnyxRendering::Settings::EInternalFormat::DEPTH24_STENCIL8, GL_DEPTH24_STENCIL8}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EFramebufferAttachment, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EFramebufferAttachment, GLenum>, 4> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EFramebufferAttachment::COLOR, GL_COLOR_ATTACHMENT0},
		std::pair{OnyxRendering::Settings::EFramebufferAttachment::DEPTH, GL_DEPTH_ATTACHMENT},
		std::pair{OnyxRendering::Settings::EFramebufferAttachment::STENCIL, GL_STENCIL_ATTACHMENT},
		std::pair{OnyxRendering::Settings::EFramebufferAttachment::DEPTH_STENCIL, GL_DEPTH_STENCIL_ATTACHMENT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EPixelType, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EPixelType, GLenum>, 2> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EPixelType::UNSIGNED_BYTE, GL_UNSIGNED_BYTE},
		std::pair{OnyxRendering::Settings::EPixelType::FLOAT, GL_FLOAT}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EUniformType, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EUniformType, GLenum>, 10> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EUniformType::INT, GL_INT},
		std::pair{OnyxRendering::Settings::EUniformType::FLOAT, GL_FLOAT},
		std::pair{OnyxRendering::Settings::EUniformType::VEC2, GL_FLOAT_VEC2},
		std::pair{OnyxRendering::Settings::EUniformType::VEC3, GL_FLOAT_VEC3},
		std::pair{OnyxRendering::Settings::EUniformType::VEC4, GL_FLOAT_VEC4},
		std::pair{OnyxRendering::Settings::EUniformType::MAT2, GL_FLOAT_MAT2},
		std::pair{OnyxRendering::Settings::EUniformType::MAT3, GL_FLOAT_MAT3},
		std::pair{OnyxRendering::Settings::EUniformType::MAT4, GL_FLOAT_MAT4},
		std::pair{OnyxRendering::Settings::EUniformType::SAMPLER_2D, GL_SAMPLER_2D},
		std::pair{OnyxRendering::Settings::EUniformType::SAMPLER_CUBE, GL_SAMPLER_CUBE}
	};
};

template <>
struct EnumValueTypeTraits<OnyxRendering::Settings::EDataType, GLenum>
{
	static constexpr std::array<std::pair<OnyxRendering::Settings::EDataType, GLenum>, 8> EnumMap =
	{
		std::pair{OnyxRendering::Settings::EDataType::BYTE, GL_BYTE},
		std::pair{OnyxRendering::Settings::EDataType::UNSIGNED_BYTE, GL_UNSIGNED_BYTE},
		std::pair{OnyxRendering::Settings::EDataType::SHORT, GL_SHORT},
		std::pair{OnyxRendering::Settings::EDataType::UNSIGNED_SHORT, GL_UNSIGNED_SHORT},
		std::pair{OnyxRendering::Settings::EDataType::INT, GL_INT},
		std::pair{OnyxRendering::Settings::EDataType::UNSIGNED_INT, GL_UNSIGNED_INT},
		std::pair{OnyxRendering::Settings::EDataType::FLOAT, GL_FLOAT},
		std::pair{OnyxRendering::Settings::EDataType::DOUBLE, GL_DOUBLE}
	};
};
