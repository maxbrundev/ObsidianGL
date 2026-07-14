#include "OnyxRendering/Resources/Parsers/MTLParser.h"

#include <fstream>
#include <sstream>

static std::string TrimWhitespace(const std::string& p_string)
{
	size_t start = p_string.find_first_not_of(" \t\r\n");

	if (start == std::string::npos) return "";
	size_t end = p_string.find_last_not_of(" \t\r\n");

	return p_string.substr(start, end - start + 1);
}

static void ReplaceBackslashes(std::string& p_string)
{
	for (auto& character : p_string)
	{
		if (character == '\\')
		{
			character = '/';
		}
	}
}

std::vector<OnyxRendering::Resources::Parsers::MaterialData> OnyxRendering::Resources::Parsers::MTLParser::Parse(const std::string& p_filePath)
{
	std::vector<MaterialData> materials;

	std::ifstream file(p_filePath);

	if (!file)
		return materials;

	MaterialData currentMaterial;
	std::string line;

	while (std::getline(file, line))
	{
		std::string trimmed = TrimWhitespace(line);

		if (trimmed.empty() || trimmed[0] == '#')
			continue;

		if (trimmed.substr(0, 7) == "newmtl ")
		{
			if (!currentMaterial.Name.empty())
			{
				materials.push_back(currentMaterial);
			}

			currentMaterial = MaterialData{};
			currentMaterial.Name = TrimWhitespace(trimmed.substr(7));
		}
		else if (trimmed.substr(0, 7) == "map_Kd ")
		{
			currentMaterial.DiffuseTexturePath = TrimWhitespace(trimmed.substr(7));
			ReplaceBackslashes(currentMaterial.DiffuseTexturePath);
		}
		else if (trimmed.substr(0, 7) == "map_Pr " || trimmed.substr(0, 7) == "map_pr ")
		{
			currentMaterial.MetallicRoughnessTexturePath = TrimWhitespace(trimmed.substr(7));
			ReplaceBackslashes(currentMaterial.MetallicRoughnessTexturePath);
		}
		else if (trimmed.size() >= 8 && (trimmed.substr(0, 8) == "map_Bump" || trimmed.substr(0, 8) == "map_bump" || trimmed.substr(0, 5) == "bump "))
		{
			size_t startPosition = trimmed.find_first_of(' ') + 1;
			currentMaterial.NormalTexturePath = TrimWhitespace(trimmed.substr(startPosition));
			ReplaceBackslashes(currentMaterial.NormalTexturePath);
		}
		else if (trimmed.substr(0, 7) == "map_Ke ")
		{
			currentMaterial.EmissiveTexturePath = TrimWhitespace(trimmed.substr(7));
			ReplaceBackslashes(currentMaterial.EmissiveTexturePath);
		}
		else if (trimmed.substr(0, 10) == "map_Ka_ao " || trimmed.substr(0, 7) == "map_ao ")
		{
			size_t startPosition = trimmed.find_first_of(' ') + 1;
			currentMaterial.AOTexturePath = TrimWhitespace(trimmed.substr(startPosition));
			ReplaceBackslashes(currentMaterial.AOTexturePath);
		}
		else if (trimmed.substr(0, 8) == "map_disp" || trimmed.substr(0, 6) == "disp " || trimmed.substr(0, 9) == "map_Disp ")
		{
			size_t startPosition = trimmed.find_first_of(' ') + 1;
			currentMaterial.DisplacementTexturePath = TrimWhitespace(trimmed.substr(startPosition));
			ReplaceBackslashes(currentMaterial.DisplacementTexturePath);
		}
		else if (trimmed.substr(0, 6) == "map_d ")
		{
			currentMaterial.MaskTexturePath = TrimWhitespace(trimmed.substr(6));
			ReplaceBackslashes(currentMaterial.MaskTexturePath);
		}
		else if (trimmed.substr(0, 3) == "Ka ")
		{
			std::istringstream stream(trimmed.substr(3));
			stream >> currentMaterial.AmbientColor.r >> currentMaterial.AmbientColor.g >> currentMaterial.AmbientColor.b;
		}
		else if (trimmed.substr(0, 3) == "Kd ")
		{
			std::istringstream stream(trimmed.substr(3));
			stream >> currentMaterial.DiffuseColor.r >> currentMaterial.DiffuseColor.g >> currentMaterial.DiffuseColor.b;
		}
		else if (trimmed.substr(0, 3) == "Ks ")
		{
			std::istringstream stream(trimmed.substr(3));
			stream >> currentMaterial.SpecularColor.r >> currentMaterial.SpecularColor.g >> currentMaterial.SpecularColor.b;
		}
		else if (trimmed.substr(0, 3) == "Ke ")
		{
			std::istringstream stream(trimmed.substr(3));
			stream >> currentMaterial.EmissiveColor.r >> currentMaterial.EmissiveColor.g >> currentMaterial.EmissiveColor.b;
		}
		else if (trimmed.substr(0, 2) == "d ")
		{
			currentMaterial.Opacity = std::stof(trimmed.substr(2));
		}
		else if (trimmed.substr(0, 3) == "Ns ")
		{
			currentMaterial.Shininess = std::stof(trimmed.substr(3));
		}
	}

	if (!currentMaterial.Name.empty())
	{
		materials.push_back(currentMaterial);
	}

	return materials;
}
