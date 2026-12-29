// Files that get their final names together, when every check of a run has passed
// (docs/design/rdm.md, "Publication"). Included after scf_driver.hpp in the application namespace
// of the program.
#pragma once

// An I/O error is one of the output directory.
template <class Action> void with_output(Action action) {
    write_side_car([&] {
        action();
        return JsonValue();
    });
}

// Without publish() the files are removed and those of their final names stay as they are.
class StagedFiles {
  public:
    // Writes and closes a file under a temporary name. Returns its description.
    template <mahoqc::RealScalar R>
    JsonValue stage(std::span<const std::span<const R>> pieces, std::span<const Index> shape,
                    std::string_view unit, std::string_view quantity,
                    const io::OutputOptions& output,
                    const std::optional<io::SpinBlockPacking>& packing = {}) {
        with_output([&] {
            files_.push_back(io::stage_side_car<R>(pieces, shape, unit, quantity, output, packing));
        });
        return files_.back().description();
    }
    // The final names, in the order of staging.
    void publish() {
        with_output([&] {
            for (io::StagedSideCar& file : files_)
                file.publish();
        });
    }

  private:
    std::vector<io::StagedSideCar> files_;
};
