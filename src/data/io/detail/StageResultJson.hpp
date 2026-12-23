#pragma once
#include <string>
namespace rhbm_gem { class ModelObject;
struct PostJointQScoreResult;
namespace stage_result_io {
std::string EncodeQScore(const PostJointQScoreResult &);
PostJointQScoreResult DecodeQScore(const std::string &);
std::string Encode(const ModelObject &);
void Decode(ModelObject &, const std::string &, bool legacy = false);
void Validate(const ModelObject &);
}}
