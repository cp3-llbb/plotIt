#pragma once

#include <string>
#include <memory>
#include <regex>
#include <vector>

namespace YAML {
    class Node;
};

class TH1;
class TObject;

namespace plotIt {

    enum Variation {
        NOMINAL = 0,
        UP = +1,
        DOWN = -1
    };

    struct Plot;
    struct File;
    struct Systematic;

    struct SystematicSet {
        std::shared_ptr<TObject> true_nominal_shape;
        std::shared_ptr<TObject> true_up_shape;
        std::shared_ptr<TObject> true_down_shape;

        std::shared_ptr<TObject> nominal_shape;
        std::shared_ptr<TObject> up_shape;
        std::shared_ptr<TObject> down_shape;

        std::string name() const;
        std::string prettyName() const;

        std::shared_ptr<TObject> workingCopy(const std::shared_ptr<TObject>& true_shape) const;

        private:
        friend struct Systematic;
        friend void updateSystematics(std::vector<SystematicSet>& sets, float factor, size_t rebin);

        SystematicSet(Systematic&);
        Systematic* parent;
    };

    void updateSystematics(std::vector<SystematicSet>& sets, float factor, size_t rebin = 1);

    struct Systematic {

        std::string name;
        std::string pretty_name;
        std::regex on;

        /**
         * Build the up and down working shapes of the set, unscaled. The
         * working nominal shape is already set, and must not be modified.
         **/
        virtual void apply(SystematicSet&);

        /**
         * Load from the file the necessary objects. Default implementation only
         * uses the nominal histogram. Up and down variation are computed when
         * apply is called.
         *
         * 'nominal' is an unscaled copy of the nominal object. It must not be
         * modified, since it is shared by all the systematics of a file.
         */
        virtual SystematicSet newSet(const std::shared_ptr<TObject>& nominal, File& file, const Plot& plot);
    };

    struct ConstantSystematic: public Systematic {
        ConstantSystematic(const YAML::Node& node);

        virtual void apply(SystematicSet&) override;

        float value;
    };

    struct LogNormalSystematic: public Systematic {
        LogNormalSystematic(const YAML::Node& node);

        virtual void apply(SystematicSet&) override;

        void eval();

        float prior = 0;
        float postfit = 0;
        float postfit_error_up = 1;
        float postfit_error_down = 1;

        float value = 0;
        float value_up = 0;
        float value_down = 0;
    };

    struct ShapeSystematic: public Systematic {
        ShapeSystematic(const YAML::Node& node);
        virtual SystematicSet newSet(const std::shared_ptr<TObject>& nominal, File& file, const Plot& plot) override;
    };

    class SystematicFactory {
        public:
            static std::shared_ptr<Systematic> create(const std::string& name, const std::string& type, const YAML::Node& node);
    };

    using SystematicPtr = std::shared_ptr<Systematic>;
};
