#include "OnyxRendering/Resources/Loaders/ShaderLoader.h"

#include <fstream>
#include <sstream>

#include "OnyxDebug/Logger.h"
#include "OnyxRendering/RHI/ShaderStage.h"
#include "OnyxRendering/RHI/ShaderProgram.h"
#include "OnyxRendering/Settings/EShaderType.h"

OnyxRendering::Resources::GLShader* OnyxRendering::Resources::Loaders::ShaderLoader::CreateFromSource(const std::string& p_vertexSource, const std::string& p_fragmentSource)
{
	RHI::ShaderStage vertexStage(OnyxRendering::Settings::EShaderType::VERTEX);
	vertexStage.Upload(p_vertexSource);

	if (auto result = vertexStage.Compile(); !result.Success)
	{
		ONYX_LOG_ERROR("ShaderLoader: VERTEX shader compile error:\n" + result.Log);

		return nullptr;
	}

	RHI::ShaderStage fragmentStage(OnyxRendering::Settings::EShaderType::FRAGMENT);
	fragmentStage.Upload(p_fragmentSource);

	if (auto result = fragmentStage.Compile(); !result.Success)
	{
		ONYX_LOG_ERROR("ShaderLoader: FRAGMENT shader compile error:\n" + result.Log);

		return nullptr;
	}

	auto* shader = new GLShader();

	shader->m_program.Attach(vertexStage);
	shader->m_program.Attach(fragmentStage);

	auto linkResult = shader->m_program.Link();

	shader->m_program.Detach(vertexStage);
	shader->m_program.Detach(fragmentStage);

	if (!linkResult.Success)
	{
		ONYX_LOG_ERROR("ShaderLoader: program link error:\n" + linkResult.Log);
		delete shader;

		return nullptr;
	}

	shader->QueryUniforms();

	return shader;
}

OnyxRendering::Resources::GLShader* OnyxRendering::Resources::Loaders::ShaderLoader::CreateFromFile(const std::string& p_filePath)
{
	std::ifstream file(p_filePath);

	if (!file)
	{
		ONYX_LOG_ERROR("ShaderLoader: failed to open shader file: " + p_filePath);

		return nullptr;
	}

	std::stringstream vertexSource;
	std::stringstream fragmentSource;
	std::stringstream* currentSource = nullptr;

	std::string line;

	while (std::getline(file, line))
	{
		if (line.find("#shader vertex") != std::string::npos)
		{
			currentSource = &vertexSource;
		}
		else if (line.find("#shader fragment") != std::string::npos)
		{
			currentSource = &fragmentSource;
		}
		else if (currentSource)
		{
			*currentSource << line << '\n';
		}
	}

	if (vertexSource.str().empty() || fragmentSource.str().empty())
	{
		ONYX_LOG_ERROR("ShaderLoader: shader file missing a #shader vertex or #shader fragment section: " + p_filePath);

		return nullptr;
	}

	return CreateFromSource(vertexSource.str(), fragmentSource.str());
}

bool OnyxRendering::Resources::Loaders::ShaderLoader::Destroy(GLShader*& p_shader)
{
	if (p_shader)
	{
		delete p_shader;
		p_shader = nullptr;

		return true;
	}

	return false;
}
