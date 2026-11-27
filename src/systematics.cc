#include <systematics.h>
#include <types.h>
#include <utilities.h>

#include "yaml-cpp/yaml.h"

#include <Math/PdfFunc.h>
#include <TH1.h>

#include <algorithm>
#include <iostream>

#include <boost/filesystem.hpp>

namespace fs = boost::filesystem;

namespace plotIt {
    SystematicSet::SystematicSet(Systematic& parent):
        parent(&parent) {

    }

    std::shared_ptr<TObject> SystematicSet::workingCopy(const std::shared_ptr<TObject>& true_shape) const {
        if (true_shape == true_nominal_shape)
            return nominal_shape;

        return std::shared_ptr<TObject>(true_shape->Clone());
    }

    void updateSystematics(std::vector<SystematicSet>& sets, float factor, size_t rebin) {

        auto process = [factor, rebin](const std::shared_ptr<TObject>& shape) {
            TH1* h = static_cast<TH1*>(shape.get());
            h->Scale(factor);
            if (rebin > 1)
                h->Rebin(rebin);
        };

        std::shared_ptr<TObject> true_nominal;
        std::shared_ptr<TObject> nominal;

        for (auto& set: sets) {
            if (! nominal || set.true_nominal_shape != true_nominal) {
                true_nominal = set.true_nominal_shape;
                nominal.reset(true_nominal->Clone());
                process(nominal);
            }

            set.nominal_shape = nominal;
            set.up_shape.reset();
            set.down_shape.reset();

            set.parent->apply(set);

            if (set.up_shape && set.up_shape != set.nominal_shape)
                process(set.up_shape);

            if (set.down_shape && set.down_shape != set.nominal_shape && set.down_shape != set.up_shape)
                process(set.down_shape);
        }
    }

    std::string SystematicSet::name() const {
        return parent->name;
    }

    std::string SystematicSet::prettyName() const {
        return parent->pretty_name;
    }

    SystematicSet Systematic::newSet(const std::shared_ptr<TObject>& nominal, File& file, const Plot& plot) {
        SystematicSet s = SystematicSet(*this);
        s.true_nominal_shape = nominal;
        s.true_up_shape = nominal;
        s.true_down_shape = nominal;

        return s;
    }

    void Systematic::apply(SystematicSet& systs) {
        systs.up_shape = systs.workingCopy(systs.true_up_shape);
        systs.down_shape = systs.workingCopy(systs.true_down_shape);
    }

    ConstantSystematic::ConstantSystematic(const YAML::Node& node) {
        if (node.IsScalar()) {
            value = node.as<float>();
            return;
        }

        value = node["value"].as<float>();
    }

    void ConstantSystematic::apply(SystematicSet& systs) {
        systs.up_shape.reset(systs.true_up_shape->Clone());
        systs.down_shape.reset(systs.true_down_shape->Clone());

        TH1* up = static_cast<TH1*>(systs.up_shape.get());
        TH1* down = static_cast<TH1*>(systs.down_shape.get());

        up->Scale(value);
        down->Scale(2 - value);
    }

    LogNormalSystematic::LogNormalSystematic(const YAML::Node& node) {
        if (node.IsScalar()) {
            prior = node.as<float>();
            eval();

            return;
        }

        prior = node["prior"].as<float>();
        if (node["post-fit"])
            postfit = node["post-fit"].as<float>();

        if (node["post-fit-error"]) {
            postfit_error_up = postfit_error_down = node["post-fit-error"].as<float>();
        }

        if (node["post-fit-error-up"]) {
            postfit_error_up = node["post-fit-error-up"].as<float>();
        }

        if (node["post-fit-error-down"]) {
            postfit_error_down = node["post-fit-error-down"].as<float>();
        }

        eval();
    }

    void LogNormalSystematic::apply(SystematicSet& systs) {
        systs.up_shape.reset(systs.true_up_shape->Clone());
        systs.down_shape.reset(systs.true_down_shape->Clone());

        TH1* up = static_cast<TH1*>(systs.up_shape.get());
        TH1* down = static_cast<TH1*>(systs.down_shape.get());

        up->Scale(value_up);
        down->Scale(value_down);
    }

    void LogNormalSystematic::eval() {
        value = exp(postfit * log(prior));
        value_up = exp((postfit + postfit_error_up) * log(prior));
        value_down = exp((postfit - postfit_error_down) * log(prior));
    }

    ShapeSystematic::ShapeSystematic(const YAML::Node& node) {

    }

    SystematicSet ShapeSystematic::newSet(const std::shared_ptr<TObject>& nominal, File& file, const Plot& plot) {

        auto result = Systematic::newSet(nominal, file, plot);

        // We need to find the up and down shape
        // Two possibilities:
        //   - we look for two objects named <nominal>__<systematic>[up|down] in the same file
        //   - we look for two objects named <nominal> in the file <nominal>__<systematic>[up|down].root

        std::array<Variation, 2> variations = {UP, DOWN};
        std::map<Variation, std::shared_ptr<TObject>*> links = {{UP, &result.true_up_shape}, {DOWN, &result.true_down_shape}};

        auto formatSystematicsName = [this](Variation variation) {
            return "__" + this->name + ((variation == UP) ? "up" : "down");
        };

        const std::string renamed_plot_name = applyRenaming(file.renaming_ops, plot.name);

        for (const auto& variation: variations) {
            std::string object_postfix = formatSystematicsName(variation);

            std::string object_name = renamed_plot_name + object_postfix;
            std::shared_ptr<TObject> object = readObject(*file.handle, object_name);

            if (object) {
                *links[variation] = object;
                continue;
            }

            auto nominal_path = fs::path(file.path);
            auto syst_path = nominal_path.parent_path();
            syst_path /= nominal_path.stem();
            syst_path += object_postfix;
            syst_path += ".root";

            auto it = file.friend_handles.find(syst_path.native());
            if (it == file.friend_handles.end()) {
                std::shared_ptr<TFile> f;
                if (fs::exists(syst_path)) {
                    f.reset(TFile::Open(syst_path.native().c_str()));
                    if (! f)
                        std::cerr << "Warning: could not open systematics file '" << syst_path.native() << "'" << std::endl;
                }
                it = file.friend_handles.emplace(syst_path.native(), f).first;
            }

            if (it->second) {
                object = readObject(*it->second, plot.name);

                if (object) {
                    *links[variation] = object;
                }
            }
        }

        return result;
    }

    std::shared_ptr<Systematic> SystematicFactory::create(const std::string& name, const std::string& type, const YAML::Node& node) {

        std::string lower_type = type;
        std::transform(lower_type.begin(), lower_type.end(), lower_type.begin(), ::tolower);

        std::shared_ptr<Systematic> result;
        if (type == "const") {
            result = std::make_shared<ConstantSystematic>(node);
        } else if (type == "lognormal" || type == "ln") {
            result = std::make_shared<LogNormalSystematic>(node);
        } else if (type == "shape") {
            result = std::make_shared<ShapeSystematic>(node);
        }

        if (result) {
            result->name = name;
            result->pretty_name = name;

            std::string on = ".*";
            if (node.IsMap()) {
                if (node["pretty-name"])
                    result->pretty_name = node["pretty-name"].as<std::string>();

                if (node["on"])
                    on = node["on"].as<std::string>();
            }

            result->on = std::regex(on);

            return result;
        }

        throw std::invalid_argument("Unknown systematic type: " + type);
    }
};
