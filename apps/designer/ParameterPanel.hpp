// ParameterPanel: every input of the design, grouped.  Meridional: the eight cylindrical
// coordinates of the initial meridional configuration and the hub / casing law (Bell &
// Mehta or linear).  Layer: hub, 25 %, mid, 75 %, tip; the construction method and its
// knobs (NACA 65, Custom families, NACA 65 + Custom fit), the placement.  Blade: number of
// blades and the 3-D mesh resolution.
#pragma once

#include "Engine.hpp"

#include <QWidget>

#include <array>
#include <functional>
#include <vector>

class QButtonGroup;
class QCheckBox;
class QComboBox;
class QDoubleSpinBox;
class QLabel;
class QPushButton;
class QSlider;
class QSpinBox;
class QTabWidget;
class QTimer;
class QGroupBox;

namespace Designer {

/// Slider + spin box for one scalar; emits changed() on user edits only.
class Knob : public QWidget
{
    Q_OBJECT
public:
    Knob(const QString& label, double lo, double hi, int decimals, QWidget* parent = nullptr, const QString& tip = {});
    void setValue(double v);  ///< silent (no changed())
    [[nodiscard]] double value() const;

signals:
    void changed(double v);

private:
    QSlider* slider_;
    QDoubleSpinBox* spin_;
    double lo_, hi_;
};

class ParameterPanel : public QWidget
{
    Q_OBJECT
public:
    explicit ParameterPanel(Session& s, QWidget* parent = nullptr);
    /// Set every widget from the session (after loading or switching the layer).
    void sync();
    void setFitStatus(const QString& t, bool running);
    /// A new geometry result: the Physical thickness fields show the achieved values again.
    void resultUpdated();
    /// Physical-mode solves run so far (self-test).
    [[nodiscard]] int physicalSolves() const { return physical_solves_; }

signals:
    void designChanged();
    void activeLayerChanged();
    void fitRequested();
    /// The Thickness tab's button: show the current layer's thickness and section side by side.
    void thicknessSectionWanted();

private:
    QWidget* meridionalPage();
    QWidget* layerPage();
    QWidget* bladePage();
    [[nodiscard]] BladeGen::Design::Layer& layer();
    void changed();
    void updateEnabled();

    Session& s_;
    bool syncing_ = false;
    // meridional
    struct Wall
    {
        QDoubleSpinBox *z_le, *r_le, *z_te, *r_te;
        QPushButton *bell, *linear;
    } hub_{}, casing_{};
    QDoubleSpinBox *ext_in_ = nullptr, *ext_out_ = nullptr;
    Knob *restagger_ = nullptr, *restagger_chord_ = nullptr;
    QComboBox* restagger_axis_ = nullptr;
    QDoubleSpinBox *restagger_z_ = nullptr, *restagger_theta_ = nullptr;
    QComboBox *stacking_mode_ = nullptr, *stacking_ref_ = nullptr;
    QDoubleSpinBox *stacking_z_ = nullptr, *stacking_theta_ = nullptr;
    QPushButton* stacking_take_ = nullptr;
    /// Z_ref, theta_ref from the current blade's first layer (its reference point stays put).
    void takeStackingPoint();
    // layer
    QButtonGroup* layers_ = nullptr;
    QComboBox* method_ = nullptr;
    Knob *stagger_ = nullptr, *theta_le_ = nullptr, *solidity_ = nullptr, *cl0_ = nullptr, *tc_ = nullptr, *chord_scale_ = nullptr;
    QComboBox* variant_ = nullptr;
    QPushButton* fit_ = nullptr;
    QLabel* fit_status_ = nullptr;
    QGroupBox *naca_box_ = nullptr, *custom_box_ = nullptr;
    QLabel* custom_hint_ = nullptr;
    std::vector<std::pair<std::string, Knob*>> custom_;
    std::vector<Knob*> ps_ctrl_;
    QComboBox* connector_ = nullptr;
    QCheckBox* enforce_c1_ = nullptr;
    // Thickness tab: Control points (the six raw knobs) or Physical (t*_max and x*_max set, the
    // smallest PS change; t*_LE / t*_TE measured at the stations)
    QWidget* thicknessModeWidget(QWidget* parent);
    void setPhysicalMode(bool on);
    [[nodiscard]] QString physicalUnavailable() const;  ///< why the Physical mode does not apply (empty: it does)
    void refreshPhysical();
    void solvePhysical();
    void cancelPhysicalEdit();  ///< drop a pending (debounced or flagged) Physical edit
    bool physical_ = false;
    bool solving_ = false;                   ///< re-entrancy guard of solvePhysical
    std::array<bool, 2> edited_{};           ///< t*_max, x*_max edited by the user since the last refresh
    QComboBox* thick_mode_ = nullptr;
    QWidget* phys_box_ = nullptr;
    std::array<QDoubleSpinBox*, 4> phys_{};  ///< t*_max, x*_max (targets), t*_LE, t*_TE (achieved)
    std::array<double, 2> shown_{};          ///< the achieved t*_max, x*_max last shown
    QTimer* phys_timer_ = nullptr;           ///< debounce: an arrow step solves once after the last step
    int physical_solves_ = 0;
    QDoubleSpinBox *x_le_ = nullptr, *x_te_ = nullptr;  ///< the stations of t*_LE, t*_TE (session only)
    QLabel* phys_status_ = nullptr;
    std::vector<Knob*> thick_knobs_;
    // blade
    QSpinBox *n_blades_ = nullptr, *rows_ = nullptr, *n_body_ = nullptr, *n_edge_ = nullptr;
    QDoubleSpinBox* clustering_ = nullptr;
    QCheckBox* mirror_ = nullptr;
};

}  // namespace Designer
