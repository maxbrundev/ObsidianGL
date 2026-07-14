#pragma once

#include <cstdint>

#include "OnyxRendering/Settings/EBlendingFactor.h"
#include "OnyxRendering/Settings/EBlendingEquation.h"
#include "OnyxRendering/Settings/EComparaisonAlgorithm.h"
#include "OnyxRendering/Settings/ECullFace.h"
#include "OnyxRendering/Settings/EFrontFace.h"
#include "OnyxRendering/Settings/EOperation.h"
#include "OnyxRendering/Settings/ERasterizationMode.h"

namespace OnyxRendering::Data
{
	struct ColorWritingMask
	{
		bool R = true;
		bool G = true;
		bool B = true;
		bool A = true;

		bool operator==(const ColorWritingMask&) const = default;
	};

	struct PipelineState
	{
		Settings::ERasterizationMode RasterizationMode = Settings::ERasterizationMode::FILL;
		Settings::ECullFace CullFace = Settings::ECullFace::BACK;
		Settings::EFrontFace FrontFace = Settings::EFrontFace::CCW;
		Settings::EComparaisonAlgorithm DepthFunc = Settings::EComparaisonAlgorithm::LESS;
		Settings::EComparaisonAlgorithm AlphaFunc = Settings::EComparaisonAlgorithm::ALWAYS;
		Settings::EComparaisonAlgorithm StencilFuncOp = Settings::EComparaisonAlgorithm::ALWAYS;
		Settings::EOperation StencilOpFail = Settings::EOperation::KEEP;
		Settings::EOperation DepthOpFail = Settings::EOperation::KEEP;
		Settings::EOperation BothOpFail = Settings::EOperation::KEEP;
		Settings::EBlendingFactor BlendingSrcFactor = Settings::EBlendingFactor::SRC_ALPHA;
		Settings::EBlendingFactor BlendingDestFactor = Settings::EBlendingFactor::ONE_MINUS_SRC_ALPHA;
		Settings::EBlendingEquation BlendingEquation = Settings::EBlendingEquation::FUNC_ADD;

		ColorWritingMask ColorWritingMask{};

		float LineWidth = 1.0f;
		float AlphaRef = 0.0f;

		uint8_t StencilFuncRef = 0x00;
		uint8_t StencilFuncMask = 0xFF;
		uint8_t StencilWriteMask = 0xFF;

		bool AlphaTest = false;
		bool Blending = false;
		bool Culling = true;
		bool DepthTest = true;
		bool DepthWriting = true;
		bool Dither = false;
		bool MultiSample = true;
		bool PolygonOffsetFill = false;
		bool SampleAlphaToCoverage = false;
		bool ScissorTest = false;
		bool StencilTest = false;

		bool operator==(const PipelineState&) const = default;
	};
}
