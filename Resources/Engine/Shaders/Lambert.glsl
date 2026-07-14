#shader vertex
#version 450 core
layout(location = 0) in vec3 aPosition;
layout(location = 1) in vec4 aColor;
layout(location = 2) in vec3 aNormal;
layout(location = 3) in vec2 aTexCoord;

layout(std140, binding = 0) uniform EngineUBO
{
    mat4 ubo_Model;
    mat4 ubo_View;
    mat4 ubo_Projection;
    vec3 ubo_ViewPos;
    float ubo_Time;
};

out vec3 vWorldPos;
out vec3 vNormal;
out vec2 vTexCoord;

void main() {
    vec4 worldPosition = ubo_Model * vec4(aPosition, 1.0);
    vWorldPos = worldPosition.xyz;
    vNormal = normalize(mat3(transpose(inverse(ubo_Model))) * aNormal);
    vTexCoord = aTexCoord;
    gl_Position = ubo_Projection * ubo_View * worldPosition;
}

#shader fragment
#version 450 core
in vec3 vWorldPos;
in vec3 vNormal;
in vec2 vTexCoord;

layout(std430, binding = 0) buffer LightSSBO {
    mat4 ssbo_Lights[];
};

uniform sampler2D uDiffuse;
uniform vec3 uDiffuseColor;
uniform float uAlphaClippingThreshold = 0.0;

out vec4 FragColor;

vec3 UnpackColor(float packedFloat) {
    uint value = floatBitsToUint(packedFloat);
    uint c0 = (value >> 24) & 0xFFu;
    uint c1 = (value >> 16) & 0xFFu;
    uint c2 = (value >>  8) & 0xFFu;
    return vec3(c0, c1, c2) / 255.0;
}

void main() {
    vec4 texel = texture(uDiffuse, vTexCoord);

    if (texel.a < uAlphaClippingThreshold) {
        discard;
    }

    vec3 albedo = texel.rgb * uDiffuseColor;
    vec3 normal = normalize(vNormal);

    vec3 lighting = vec3(0.1);

    for (uint i = 0u; i < ssbo_Lights.length(); ++i) {
        mat4 light = ssbo_Lights[i];

        int type = int(light[3][0]);
        float intensity = light[3][3];
        vec3 lightColor = UnpackColor(light[2][0]);

        vec3 lightDir;
        float attenuation = 1.0;

        if (type == 0) {
            lightDir = normalize(-light[1].xyz);
        } else {
            vec3 lightPos = light[0].xyz;
            vec3 toLight = lightPos - vWorldPos;
            float dist = length(toLight);
            lightDir = toLight / dist;

            float constant = light[0][3];
            float linear = light[1][3];
            float quadratic = light[2][3];
            attenuation = 1.0 / (constant + linear * dist + quadratic * dist * dist);
        }

        float diffuse = max(dot(normal, lightDir), 0.0);
        lighting += diffuse * lightColor * intensity * attenuation;
    }

    FragColor = vec4(albedo * lighting, texel.a);
}
