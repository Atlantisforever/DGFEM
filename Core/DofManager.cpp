#include "DofManager.h"

#include "Element.h"
#include "Node.h"
#include "Part.h"
#include "../EngineModle/FEMModel/FemModle.h"
#include "../EngineModle/FEMModel/Interaction/Binding/ConnectorSection.h"
#include "Reader_KeyFile.h"

#include <algorithm>
#include <array>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace DGFEM {
namespace {

std::string meshLabel(const Part* part) {
    if (!part) return "Model geometry without a Part";
    if (const auto* instance = part->instance())
        return "Instance '" + instance->name() + "' (source Part '" + instance->sourcePartName() + "')";
    if (const auto* model = part->model()) {
        if (part == model->assembly().geometryPart())
            return "Assembly '" + model->assembly().name() + "' direct geometry";
        if (part == model->modelGeometryPart()) return "Model direct geometry";
    }
    return "Part '" + part->name() + "'";
}

std::runtime_error layoutError(const Element& element, const std::string& reason) {
    return std::runtime_error("DofManager: " + meshLabel(element.part()) +
        ", element " + std::to_string(element.getId()) + " (" + element.type() + "): " + reason);
}

const ElementSet* connectorElementSet(const FemModle& model, const ConnectorSection& section,
                                      const Part& part) {
    auto name = section.elsetName();
    const auto& assembly = model.assembly();
    const Instance* owner = part.instance();
    const Instance* instance = section.instance();
    if (!instance && section.assemblyScoped()) {
        Reader_KeyFile::stripQualifier(name, assembly.name());
        const auto separator = Reader_KeyFile::labelSeparator(name);
        if (separator != std::string::npos) {
            instance = assembly.findInstance(name.substr(0, separator));
            if (instance) name.erase(0, separator + 1);
        }
    }

    if (instance) {
        return instance == owner && instance->assembly() == &assembly ? instance->findElementSet(name) : nullptr;
    }

    if (section.assemblyScoped()) return assembly.sets().findElementSet(name);

    if (!section.sourcePartName().empty()) {
        if (!owner || Reader_KeyFile::labelKey(owner->sourcePartName()) !=
                          Reader_KeyFile::labelKey(section.sourcePartName())) return nullptr;
        return part.findElementSet(name);
    }
    if (section.part()) return section.part() == &part ? part.findElementSet(name) : nullptr;

    return model.sets().findElementSet(name);
}

ElementDofLayout connectorLayout(const FemModle& model, const Element& element,
                                 const std::vector<const ConnectorSection*>& sections,
                                 std::unordered_set<const ElementSet*>& validatedSets) {
    if (element.type() != "CONN3D2" || element.numNodes() > 2)
        throw layoutError(element, "unsupported connector or invalid connectivity");

    const ConnectorSection* matched = nullptr;
    int priority = 0;
    bool ambiguous = false;
    for (const ConnectorSection* section : sections) {
        const auto* set = connectorElementSet(model, *section, *element.part());
        if (!set) continue;
        if (validatedSets.insert(set).second) model.validateElementSet(*set);
        if (!model.elementSetContains(*set, element)) continue;
        const int candidate = section->instance() ? 4 : section->assemblyScoped() ? 3 :
                              (section->part() || !section->sourcePartName().empty()) ? 2 : 1;
        if (candidate < priority) continue;
        if (candidate == priority) {
            ambiguous = true;
            continue;
        }
        matched = section;
        priority = candidate;
        ambiguous = false;
    }
    if (ambiguous) throw layoutError(element, "multiple *CONNECTOR SECTION assignments");
    if (!matched || matched->data().empty())
        throw layoutError(element, "missing *CONNECTOR SECTION with a connection type");

    bool translation = false;
    bool rotation = false;
    bool rotateFirstEnd = false;
    bool rotateSecondEnd = false;
    bool join = false;
    for (const auto& field : Reader_KeyFile::splitComma(matched->data().front())) {
        const auto type = Reader_KeyFile::toUpper(Reader_KeyFile::trim(field));
        if (type.empty()) continue;
        if ((type == "AXIAL" || type == "JOIN" || type == "LINK" ||
             type == "CARTESIAN" || type == "PROJECTION CARTESIAN") && !translation) {
            translation = true;
            join = type == "JOIN";
            rotateSecondEnd = type == "PROJECTION CARTESIAN";
            rotateFirstEnd = type == "CARTESIAN" || rotateSecondEnd;
        } else if ((type == "REVOLUTE" || type == "ROTATION") && !rotation) {
            rotation = true;
        } else if ((type == "HINGE" || type == "BEAM") && !translation && !rotation) {
            translation = rotation = true;
        } else {
            throw layoutError(element, "unsupported or conflicting connector type '" + type + "'");
        }
    }
    if (!translation && !rotation) throw layoutError(element, "empty connector type");

    ElementDofLayout layout;
    for (std::size_t node = 0; node < element.nodes().size(); ++node) {
        const bool firstEnd = node == 0 && !element.connectorGroundAtFirstEnd();
        const bool usesRotation = rotation || (firstEnd ? rotateFirstEnd : rotateSecondEnd);
        if (translation)
            for (int component = Node::kDofUx; component <= Node::kDofUz; ++component)
                layout.entries.push_back({node, component});
        // JOIN 跟随第一端已有的转动，但自身不激活转动自由度。
        if (usesRotation || (join && firstEnd))
            for (int component = Node::kDofRx; component <= Node::kDofRz; ++component)
                layout.entries.push_back({node, component, !usesRotation});
    }
    return layout;
}

} // namespace

const DofManager::NodeDof* DofManager::nodeDof(int globalDof) const noexcept {
    if (globalDof < 1) return nullptr;
    const auto index = static_cast<std::size_t>(globalDof - 1);
    return index < nodeDofs_.size() ? &nodeDofs_[index] : nullptr;
}

const ElementDofLayout& DofManager::layout(const Element& element) const {
    return elementDofs_.at(&element).layout;
}

const std::vector<int>& DofManager::locationVector(const Element& element) const {
    return elementDofs_.at(&element).location;
}

void DofManager::clear() noexcept {
    for (const auto& dof : nodeDofs_) dof.node->setGlobalDof(dof.component, -1);
    nodeDofs_.clear();
    elementDofs_.clear();
    ready_ = false;
}

void DofManager::build(FemModle& model) {
    // 重建自由度管理器：清除上一次的编号、单元布局和定位向量。
    clear();
    const auto& nodes = model.nodes();

    // 确认每个 Instance 都关联着属于自己的计算 Part，避免把错误网格纳入自由度编号。
    for (const Instance* instance : model.assembly().instances()) {
        const Part* part = instance->part();
        if (!part || part->instance() != instance)
            throw std::runtime_error("DofManager: invalid mesh ownership for instance '" + instance->name() + "'");
    }

    // 收集全局 ConnectorSection；带 stepIndex 的截面属于分析步，不参与模型级 DOF 建立。
    std::vector<const ConnectorSection*> connectorSections;
    for (const auto& interaction : model.interactions())
        if (const auto* connector = dynamic_cast<const ConnectorSection*>(interaction.get()))
            if (connector->stepIndex() < 0) connectorSections.push_back(connector);
    // 同一个单元集合只校验一次，供后续连接器截面匹配时复用。
    std::unordered_set<const ElementSet*> validatedSets;

    // 第一阶段：遍历各计算 Part 的单元，验证拓扑和自由度布局，并收集节点需要激活的自由度。
    // 以下两个容器暂存计算结果；全部校验通过前，不写回 Node 的全局自由度编号。
    std::vector<Node::DofMask> activeDofsByNode(nodes.size());
    std::unordered_map<const Element*, ElementDofs> elementDofsByElement;
    elementDofsByElement.reserve(model.elements().size());
    for (const Part* part : model.parts()) {
        for (const Element* element : part->elements()) {
            // 单元必须属于当前 Part，且其节点指针拓扑已经由模型装配阶段绑定。
            if (element->part() != part || !element->topologyBound())
                throw layoutError(*element, "invalid Part ownership or unbound node topology");

            // 根据单元类型获取自由度布局：连接器从 ConnectorSection 解析，其他单元由自身提供。
            std::optional<ElementDofLayout> layout;
            if (element->category() == Element::Category::Connector) {
                layout = connectorLayout(model, *element, connectorSections, validatedSets);
            } else {
                try {
                    layout = element->dofLayout(element->section());
                } catch (const std::exception& error) {
                    throw layoutError(*element, error.what());
                }
            }

            // 没有布局或布局为空时，无法为该单元建立全局自由度映射。
            if (!layout.has_value() || layout->entries.empty())
                throw layoutError(*element, "unsupported nodal DOF layout or invalid node count");

            // 将单元局部节点映射到 model.nodes() 的下标，并核对节点编号和拓扑指针一致。
            std::vector<std::size_t> nodeIndices;
            nodeIndices.reserve(element->nodes().size());
            for (std::size_t localNode = 0; localNode < element->nodes().size(); ++localNode) {
                const Node* node = element->nodes()[localNode];
                const int index = node ? model.localIdOf(node->getId()) : -1;
                if (index < 0 || static_cast<std::size_t>(index) >= nodes.size() ||
                    nodes[static_cast<std::size_t>(index)] != node ||
                    node->getId() != element->nodeIds()[localNode])
                    throw layoutError(*element, "invalid topology at local node " + std::to_string(localNode) +
                        " (model node " + std::to_string(element->nodeIds()[localNode]) + ")");
                nodeIndices.push_back(static_cast<std::size_t>(index));
            }

            // 检查单元局部布局中的节点下标和自由度分量；记录本单元实际激活的节点自由度。
            // requiresExistingActivation 表示该布局项只有在对应 DOF 已被其他布局项激活时才保留。
            std::vector<Node::DofMask> localComponents(nodeIndices.size());
            for (const auto& entry : layout->entries) {
                // 先验证布局项引用的局部节点和 DOF 槽位，保证后续索引安全。
                if (entry.nodeIndex >= nodeIndices.size())
                    throw layoutError(*element, "invalid local node index in DOF layout");
                if (entry.component < 0 || entry.component >= Node::kMaxDof)
                    throw layoutError(*element, "invalid DOF component in local layout");

                const std::size_t localNode = entry.nodeIndex;
                const std::size_t component = static_cast<std::size_t>(entry.component);
                Node::DofMask& localNodeComponents = localComponents[localNode];
                // 一个单元不能在同一个局部节点上重复声明同一自由度分量。
                if (localNodeComponents.test(component)) {
                    const Node* node = element->nodes()[localNode];
                    throw layoutError(*element, "duplicate DOF component at INP node " +
                        std::to_string(node->externalId()));
                }
                localNodeComponents.set(component);

                // 条件项只加入单元定位向量，不独立激活节点上的全局自由度。
                if (entry.requiresExistingActivation) continue;

                // 将此项并入对应模型节点的激活掩码；多个单元共享节点时自然形成并集。
                const std::size_t modelNodeIndex = nodeIndices[localNode];
                activeDofsByNode[modelNodeIndex].set(component);
            }

            // 保存单元布局；后续会据此生成该单元的全局定位向量。
            if (!elementDofsByElement.emplace(element, ElementDofs{std::move(*layout), {}}).second)
                throw layoutError(*element, "element registered more than once");
        }
    }

    // 核对 Part 单元列表与模型级单元视图一致，确保没有漏登记或重复登记的单元。
    if (elementDofsByElement.size() != model.elements().size())
        throw std::runtime_error("DofManager: model and Part element registries do not agree");
    for (const Element* element : model.elements())
        if (elementDofsByElement.find(element) == elementDofsByElement.end())
            throw std::runtime_error("DofManager: element is registered without a model Part");

    // 统计所有节点被激活的自由度总数，并确认全局编号可用 int 表示。
    std::size_t total = 0;
    for (const auto& mask : activeDofsByNode) total += mask.count();
    if (total > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::runtime_error("DofManager: global DOF count exceeds int capacity");

    // 第二阶段：按 model.nodes() 顺序、再按自由度分量顺序分配连续的全局编号。
    // 未激活的分量保留为 -1；nodeDofs 同时记录每个全局编号对应的节点和分量。
    std::vector<std::array<int, Node::kMaxDof>> numbers(nodes.size());
    std::vector<NodeDof> nodeDofs;
    nodeDofs.reserve(total);
    for (std::size_t index = 0; index < nodes.size(); ++index) {
        numbers[index].fill(-1);
        for (int component = 0; component < Node::kMaxDof; ++component) {
            if (!activeDofsByNode[index].test(static_cast<std::size_t>(component))) continue;
            numbers[index][static_cast<std::size_t>(component)] = static_cast<int>(nodeDofs.size() + 1);
            nodeDofs.push_back({nodes[index], component});
        }
    }

    // 根据全局编号表生成每个单元的定位向量（location vector）。
    // 对 requiresExistingActivation 项，仅保留已被其他布局激活的自由度。
    for (auto& [element, dofs] : elementDofsByElement) {
        auto& entries = dofs.layout.entries;
        entries.erase(std::remove_if(entries.begin(), entries.end(), [&](const auto& entry) {
            if (!entry.requiresExistingActivation) return false;
            const auto index = static_cast<std::size_t>(model.localIdOf(element->nodes()[entry.nodeIndex]->getId()));
            return !activeDofsByNode[index].test(static_cast<std::size_t>(entry.component));
        }), entries.end());
        if (entries.empty()) throw layoutError(*element, "no active entries in the local DOF layout");
        dofs.location.reserve(entries.size());
        for (const auto& entry : entries) {
            const Node* node = element->nodes()[entry.nodeIndex];
            const auto index = static_cast<std::size_t>(model.localIdOf(node->getId()));
            const int number = numbers[index][static_cast<std::size_t>(entry.component)];
            if (number <= 0 || static_cast<std::size_t>(number) > nodeDofs.size())
                throw layoutError(*element, "invalid location at INP node " + std::to_string(node->externalId()));
            dofs.location.push_back(number);
        }
    }

    // 最后统一提交临时结果：交换容器后写回 Node 的全局编号，避免校验失败时留下部分结果。
    nodeDofs_.swap(nodeDofs);
    elementDofs_.swap(elementDofsByElement);
    for (std::size_t global = 0; global < nodeDofs_.size(); ++global) {
        const auto& dof = nodeDofs_[global];
        dof.node->setGlobalDof(dof.component, static_cast<int>(global + 1));
    }
    ready_ = true;
}

void DofManager::summary(const FemModle& model, std::ostream& out) const {
    if (!ready_) {
        out << "[DofManager] DOFs have not been built\n";
        return;
    }
    out << "[DofManager] " << numDofs() << " global DOFs\n";
    std::unordered_map<const Part*, std::size_t> nodalCounts;
    for (const auto& dof : nodeDofs_) ++nodalCounts[dof.node->part()];

    std::vector<const Part*> accounted(numDofs(), nullptr);
    for (const Part* part : model.parts()) {
        const auto mesh = meshLabel(part);
        std::size_t used = 0;
        for (const Element* element : part->elements()) {
            out << "  " << mesh << " element " << element->getId()
                << " (" << element->type() << "):";
            const auto& entries = layout(*element).entries;
            const auto& location = locationVector(*element);
            for (std::size_t i = 0; i < location.size(); ++i) {
                const auto id = static_cast<std::size_t>(location[i] - 1);
                if (accounted[id] != part) {
                    accounted[id] = part;
                    ++used;
                }
                out << " (" << entries[i].nodeIndex << "," << entries[i].component + 1
                    << ")->" << location[i];
            }
            out << '\n';
        }
        out << "  " << mesh << ": " << nodalCounts[part] << " DOFs on its nodes, "
            << used << " DOFs used by its elements\n";
    }
    for (const Node* node : model.nodes()) {
        out << "  Node " << node->getId() << " (INP " << node->externalId()
            << ", " << meshLabel(node->part()) << "):";
        for (int component = 0; component < Node::kMaxDof; ++component) {
            const int equation = node->globalDof(component);
            if (equation > 0) out << ' ' << component + 1 << '=' << equation;
        }
        if (node->elements().empty()) out << " [no connected elements]";
        if (std::any_of(node->elements().begin(), node->elements().end(), [node](const Element* element) {
                return element->part() != node->part();
            })) out << " [referenced by another mesh]";
        out << '\n';
    }
}

} // namespace DGFEM
