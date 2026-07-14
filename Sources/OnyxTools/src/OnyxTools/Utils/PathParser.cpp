#include "OnyxTools/Utils/PathParser.h"

#include <algorithm>
#include <cctype>

std::string OnyxTools::Utils::PathParser::MakeWindowsStyle(const std::string& p_path)
{
	std::string result;
	result.resize(p_path.size());

	for (size_t i = 0; i < p_path.size(); ++i)
	{
		result[i] = p_path[i] == '/' ? '\\' : p_path[i];
	}

	return result;
}

std::string OnyxTools::Utils::PathParser::MakeNonWindowsStyle(const std::string& p_path)
{
	std::string result;
	result.resize(p_path.size());

	for (size_t i = 0; i < p_path.size(); ++i)
	{
		result[i] = p_path[i] == '\\' ? '/' : p_path[i];
	}

	return result;
}

std::string OnyxTools::Utils::PathParser::GetFriendlyPath(const std::string& p_path)
{
	const std::string normalized = MakeNonWindowsStyle(p_path);

	if (!normalized.empty() && normalized[0] == ':')
		return "{ENGINE}/" + normalized.substr(1);

	return normalized;
}

std::string OnyxTools::Utils::PathParser::GetContainingFolder(const std::string& p_path)
{
	std::string result;

	bool extraction = false;

	for (auto it = p_path.rbegin(); it != p_path.rend(); ++it)
	{
		if (extraction)
			result += *it;

		if (!extraction && it != p_path.rbegin() && (*it == '\\' || *it == '/'))
			extraction = true;
	}

	std::reverse(result.begin(), result.end());

	if (!result.empty() && result.back() != '\\')
		result += '\\';

	return result;
}

std::string OnyxTools::Utils::PathParser::GetElementName(const std::string& p_path)
{
	std::string path = p_path;

	if (!path.empty() && path.back() == '\\')
		path.pop_back();

	std::string result;

	for (auto it = path.rbegin(); it != path.rend() && *it != '\\' && *it != '/'; ++it)
	{
		result += *it;
	}

	std::reverse(result.begin(), result.end());

	return result;
}

std::string OnyxTools::Utils::PathParser::GetExtension(const std::string& p_path)
{
	std::string result;

	for (auto it = p_path.rbegin(); it != p_path.rend() && *it != '.'; ++it)
	{
		result += *it;
	}

	std::reverse(result.begin(), result.end());

	return result;
}

std::string OnyxTools::Utils::PathParser::FileTypeToString(EFileType p_fileType)
{
	switch (p_fileType)
	{
	case EFileType::MODEL: return "Model";
	case EFileType::TEXTURE: return "Texture";
	case EFileType::SHADER: return "Shader";
	case EFileType::FONT: return "Font";
	default: return "Unknown";
	}
}

OnyxTools::Utils::PathParser::EFileType OnyxTools::Utils::PathParser::StringToFileType(const std::string& p_type)
{
	if (p_type == "Model") return EFileType::MODEL;
	if (p_type == "Texture") return EFileType::TEXTURE;
	if (p_type == "Shader") return EFileType::SHADER;
	if (p_type == "Font") return EFileType::FONT;

	return EFileType::UNKNOWN;
}

OnyxTools::Utils::PathParser::EFileType OnyxTools::Utils::PathParser::GetFileType(const std::string& p_path)
{
	std::string extension = GetExtension(p_path);
	std::transform(extension.begin(), extension.end(), extension.begin(), ::tolower);

	if (extension == "obj" || extension == "fbx") return EFileType::MODEL;
	if (extension == "png" || extension == "jpeg" || extension == "jpg" || extension == "tga" || extension == "hdr") return EFileType::TEXTURE;
	if (extension == "glsl") return EFileType::SHADER;
	if (extension == "ttf") return EFileType::FONT;

	return EFileType::UNKNOWN;
}
