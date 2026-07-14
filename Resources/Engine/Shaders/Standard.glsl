#shader vertex
#version 450 core
layout(location = 0) in vec3 aPosition;
layout(location = 1) in vec4 aColor;
layout(location = 2) in vec3 aNormal;
layout(location = 3) in vec2 aTexCoord;
layout(location = 4) in vec3 aTangent;

layout(std140, binding = 0) uniform EngineUBO
{
    mat4 ubo_Model;
    mat4 ubo_View;
    mat4 ubo_Projection;
    vec3 ubo_ViewPos;
    float ubo_Time;
};

out vec3 vFragPos;
out vec3 vNormal;
out vec2 vTexCoord;
out vec3 vTangent;

void main() {
    vFragPos = vec3(ubo_Model * vec4(aPosition, 1.0));
    mat3 normalMatrix = transpose(inverse(mat3(ubo_Model)));
    vNormal = normalize(normalMatrix * aNormal);
    vTexCoord = aTexCoord;
    vTangent = normalize(normalMatrix * aTangent);
    gl_Position = ubo_Projection * ubo_View * vec4(vFragPos, 1.0);
}

#shader fragment
#version 450 core
in vec3 vFragPos;
in vec3 vNormal;
in vec2 vTexCoord;
in vec3 vTangent;

layout(std140, binding = 0) uniform EngineUBO
{
    mat4 ubo_Model;
    mat4 ubo_View;
    mat4 ubo_Projection;
    vec3 ubo_ViewPos;
    float ubo_Time;
};

layout(std430, binding = 0) buffer LightSSBO {
    mat4 ssbo_Lights[];
};

uniform sampler2D uDiffuse;
uniform sampler2D uMetallicRoughness;
uniform sampler2D uNormal;
uniform sampler2D uEmissive;
uniform sampler2D uAmbientOcclusion;
uniform sampler2D uMask;
uniform vec3 uAlbedo = vec3(1.0);
uniform float uMetallic = 1.0;
uniform float uRoughness = 1.0;
uniform float uNormalStrength = 1.0;
uniform float uEmissiveStrength = 0.0;
uniform float uAmbientStrength = 0.02;
uniform float uAlphaClippingThreshold = 0.0;

out vec4 FragColor;

const float PI = 3.14159265359;

vec3 UnpackColor(float packedFloat) {
    uint value = floatBitsToUint(packedFloat);
    uint c0 = (value >> 24) & 0xFFu;
    uint c1 = (value >> 16) & 0xFFu;
    uint c2 = (value >>  8) & 0xFFu;
    return vec3(c0, c1, c2) / 255.0;
}

float DistributionGGX(vec3 N, vec3 H, float roughness) {
    float a = roughness * roughness;
    float a2 = a * a;
    float NdotH = max(dot(N, H), 0.0);
    float NdotH2 = NdotH * NdotH;
    float denom = (NdotH2 * (a2 - 1.0) + 1.0);
    denom = PI * denom * denom;
    return a2 / max(denom, 1e-7);
}

float GeometrySchlickGGX(float NdotV, float roughness) {
    float r = roughness + 1.0;
    float k = (r * r) / 8.0;
    return NdotV / max(NdotV * (1.0 - k) + k, 1e-7);
}

float GeometrySmith(vec3 N, vec3 V, vec3 L, float roughness) {
    float NdotV = max(dot(N, V), 0.0);
    float NdotL = max(dot(N, L), 0.0);
    return GeometrySchlickGGX(NdotL, roughness) * GeometrySchlickGGX(NdotV, roughness);
}

vec3 FresnelSchlick(float cosTheta, vec3 F0) {
    return F0 + (vec3(1.0) - F0) * pow(clamp(1.0 - cosTheta, 0.0, 1.0), 5.0);
}

vec3 CalculatePBRLighting(vec3 N, vec3 V, vec3 L, vec3 H, vec3 albedo, float metallic, float roughness, vec3 radiance) {
    vec3 F0 = mix(vec3(0.04), albedo, metallic);

    float NDF = DistributionGGX(N, H, roughness);
    float G = GeometrySmith(N, V, L, roughness);
    vec3 F = FresnelSchlick(max(dot(H, V), 0.0), F0);

    vec3 numerator = NDF * G * F;
    float denominator = 4.0 * max(dot(N, V), 0.0) * max(dot(N, L), 0.0) + 1e-7;
    vec3 specular = numerator / denominator;

    vec3 kS = F;
    vec3 kD = (vec3(1.0) - kS) * (1.0 - metallic);

    float NdotL = max(dot(N, L), 0.0);
    return (kD * albedo / PI + specular) * radiance * NdotL;
}

vec3 ApplyNormalMapping(vec2 uv, vec3 N, vec3 T, float strength) {
    vec3 sampled = texture(uNormal, uv).rgb * 2.0 - 1.0;
    sampled.x *= strength;
    sampled.y *= strength;
    sampled.z = sqrt(max(1.0 - sampled.x * sampled.x - sampled.y * sampled.y, 0.0));
    sampled = normalize(sampled);

    vec3 orthoTangent = normalize(T - dot(T, N) * N);
    vec3 bitangent = normalize(cross(N, orthoTangent));
    mat3 TBN = mat3(orthoTangent, bitangent, N);
    return normalize(TBN * sampled);
}

void main() {
    vec4 diffuseSample = texture(uDiffuse, vTexCoord);
    vec3 albedo = pow(diffuseSample.rgb, vec3(2.2)) * uAlbedo;
    float alpha = diffuseSample.a * texture(uMask, vTexCoord).r;

    if (alpha < uAlphaClippingThreshold) {
        discard;
    }

    vec4 metallicRoughnessSample = texture(uMetallicRoughness, vTexCoord);
    float metallic = clamp(metallicRoughnessSample.b * uMetallic, 0.0, 1.0);
    float roughness = clamp(metallicRoughnessSample.g * uRoughness, 0.04, 1.0);
    float ao = clamp(texture(uAmbientOcclusion, vTexCoord).r, 0.0, 1.0);

    vec3 N = ApplyNormalMapping(vTexCoord, normalize(vNormal), normalize(vTangent), uNormalStrength);
    vec3 V = normalize(ubo_ViewPos - vFragPos);

    vec3 Lo = vec3(0.0);

    for (uint i = 0u; i < ssbo_Lights.length(); ++i) {
        mat4 light = ssbo_Lights[i];

        int type = int(light[3][0]);
        float intensity = light[3][3];
        vec3 lightColor = UnpackColor(light[2][0]);

        vec3 L;
        float attenuation = 1.0;

        if (type == 0) {
            L = normalize(-light[1].xyz);
        } else {
            vec3 lightPos = light[0].xyz;
            vec3 toLight = lightPos - vFragPos;
            float dist = length(toLight);
            L = toLight / dist;

            float constant = light[0][3];
            float linear = light[1][3];
            float quadratic = light[2][3];
            attenuation = 1.0 / (constant + linear * dist + quadratic * dist * dist);
        }

        vec3 H = normalize(V + L);
        vec3 radiance = lightColor * intensity * attenuation;
        Lo += CalculatePBRLighting(N, V, L, H, albedo, metallic, roughness, radiance);
    }

    vec3 ambient = albedo * uAmbientStrength * ao;
    vec3 emissive = texture(uEmissive, vTexCoord).rgb * uEmissiveStrength;

    vec3 color = ambient + Lo + emissive;
    color = color / (color + vec3(1.0));
    color = pow(color, vec3(1.0 / 2.2));

    FragColor = vec4(color, alpha);
}
