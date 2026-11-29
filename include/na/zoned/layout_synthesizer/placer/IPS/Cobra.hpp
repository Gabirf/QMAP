
#pragma once
#include "na/zoned/layout_synthesizer/placer/IPS/Common.hpp"

#include "ir/Definitions.hpp"

#include <cstddef>
#include <span>

namespace na::zoned::ips::cobra {

struct ZoneSlot {
  std::size_t id{0};
  Site site;
  double score{0.0};
  mutable std::optional<qc::Qubit> qubit{std::nullopt};

  explicit ZoneSlot(Site s, std::size_t slotId = 0, double sc = 0.0,
                    std::optional<qc::Qubit> q = std::nullopt)
      : id(slotId), site(std::move(s)), score(sc), qubit(q) {}

  auto operator==(const ZoneSlot& other) const noexcept -> bool {
    return site == other.site;
  }

  auto operator<(const ZoneSlot& other) const noexcept -> bool {
    if (score != other.score) {
      return score < other.score;
    } else {
      return id < other.id;
    }
  }
};

struct InteractionWeightMatrix {
private:
  std::size_t n_{0};
  std::vector<double> weights_;

public:
  explicit InteractionWeightMatrix(std::size_t nQubits)
      : n_(nQubits), weights_(nQubits * nQubits, 0.0) {}

  void addInteraction(qc::Qubit q1, qc::Qubit q2, double weight) {
    weights_[q1 * n_ + q2] += weight;
    weights_[q2 * n_ + q1] += weight;
  }

  [[nodiscard]] auto getWeight(qc::Qubit q1, qc::Qubit q2) const -> double {
    return weights_[q1 * n_ + q2];
  }

  [[nodiscard]] auto getRowSplice(qc::Qubit q1) const {
    std::vector<qc::Qubit> result;

    const auto& srcStart = weights_.begin() + q1 * n_;

    return std::span{srcStart, n_};
  }

  [[nodiscard]] auto getQubitNum() const -> std::size_t { return n_; }
};

/**
 * @brief Computes the initial placement of qubits onto storage sites using
 * COBRA.
 *
 * Seeds placement at the site closest to the entanglement zone, then
 * iteratively expands placement outward using a priority search queue of
 * adjacent slots to place tightly coupled qubits in neighboring traps.
 *
 * @param nQubits Number of logical qubits in the circuit.
 * @param twoQubitGateLayers Layers of 2-qubit gates representing circuit
 * interactions.
 * @param architecture Target zoned neutral-atom hardware architecture.
 * @param reverseInitialPlacement If true, places qubits starting from the row
 * closest to the entanglement zone in reverse orientation.
 * @param pruneCenter If true, no qubits will be placed in the center 2 columns
 * of the storage zone if possible.
 * @return Mapping from logical qubits to physical sites (SLM traps).
 */
[[nodiscard]] auto
getAssignments(const std::size_t nQubits,
                    const std::vector<TwoQubitGateLayer>& twoQubitGateLayers,
                    const Architecture& architecture,
                    const bool reverseInitialPlacement,
                    const std::optional<common::PruningFn> pruningFunc)-> std::unordered_map<qc::Qubit, Site>;

} // namespace na::zoned::ips::cobra
