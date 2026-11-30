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
class QToolButton;
class QVBoxLayout;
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

/// NACA 65 herrig_round_te's TE radius: a drop-down of the three published radii, 0.15 %, 1 % and 2 % of the nominal
/// chord (Naca65Params::te_radius 0.0015, 0.01, 0.02; validate() accepts no other).  Shared by the Designer's NACA box
/// and the TURBOlenza blade page.
[[nodiscard]] QComboBox* makeTeRadiusCombo(QWidget* parent);
/// Shows the radius r without a signal: its item, or, for a value of a loaded design that is none of the three, an extra
/// item that shows it and flags it invalid.  The value is not changed or clamped: the section of that layer is refused
/// when it is built (Naca65Params::validate), like any other invalid parameter.
void setTeRadiusCombo(QComboBox* c, double r);
/// The radius of item i of a makeTeRadiusCombo combo.
[[nodiscard]] double teRadiusOf(const QComboBox* c, int i);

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
    /// Physical-thickness solves run so far (self-test).
    [[nodiscard]] int physicalSolves() const { return physical_solves_; }
    /// Switches the active layer's PS construction method without asking: to DirectOffsets by
    /// evaluating the law (geometry kept); to ThicknessLaw by fitting the law (fit_law) or with
    /// the stored law values.  The selector's own path asks the user first (requestPsMode).
    void applyPsMode(BladeGen::Profile::PsMode m, bool fit_law);
    /// The PS & Thickness tab's status line (a refused drag, a refused edit, a conversion).
    void showPsStatus(const QString& text, bool error);
    /// Self-test: answer the Offsets -> Law dialog without showing it (0 fit the law, 1 the stored
    /// law values, 2 cancel; -1 ask the user, the default).
    void setPsModeDialogAnswer(int a) { dialog_answer_ = a; }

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
    QComboBox* te_r_ = nullptr;  ///< NACA 65 herrig_round_te: the TE circle radius (shown for that variant only)
    QLabel* te_point_ = nullptr;  ///< NACA 65 herrig_round_te: te_point_x and the nominal chord (readout)
    void refreshTePoint();
    QPushButton* fit_ = nullptr;
    QLabel* fit_status_ = nullptr;
    QGroupBox *naca_box_ = nullptr, *custom_box_ = nullptr;
    QLabel* custom_hint_ = nullptr;
    std::vector<std::pair<std::string, Knob*>> custom_;
    std::vector<Knob*> ps_ctrl_;
    QComboBox* connector_ = nullptr;
    QCheckBox* enforce_c1_ = nullptr;
    // PS & Thickness tab: the construction method (thickness law / direct offsets), the measured
    // physical thickness (editing t_max or its position solves once), the PS handles, the free PS
    // points (station, offset), the raw law values (law only, collapsed)
    QWidget* psThicknessPage(QWidget* parent);
    void updatePsModeUi();
    void refreshPsOffsets();
    /// The selector asks for another construction method: Law -> Offsets converts (geometry kept);
    /// Offsets -> Law asks the user (fit the law, or the stored law values; the geometry may change).
    void requestPsMode(BladeGen::Profile::PsMode m);
    /// Empty when the edit before -> after passes the geometry checks (new errors only), else why not.
    [[nodiscard]] static std::string geometryProblem(const BladeGen::Profile::ProfileParams& before, const BladeGen::Profile::ProfileParams& after);
    int dialog_answer_ = -1;
    [[nodiscard]] QString physicalUnavailable() const;  ///< why the physical thickness cannot be solved for (empty: it can)
    void refreshPhysical();
    void solvePhysical();
    void cancelPhysicalEdit();  ///< drop a pending (debounced or flagged) Physical edit
    bool physical_ = true;  ///< the physical thickness is always shown
    bool solving_ = false;                   ///< re-entrancy guard of solvePhysical
    std::array<bool, 2> edited_{};           ///< t*_max, x*_max edited by the user since the last refresh
    QWidget* phys_box_ = nullptr;
    std::array<QDoubleSpinBox*, 4> phys_{};  ///< t*_max, x*_max (targets), t*_LE, t*_TE (achieved)
    std::array<double, 2> shown_{};          ///< the achieved t*_max, x*_max last shown
    QTimer* phys_timer_ = nullptr;           ///< debounce: an arrow step solves once after the last step
    int physical_solves_ = 0;
    QDoubleSpinBox *x_le_ = nullptr, *x_te_ = nullptr;  ///< the stations of t*_LE, t*_TE (session only)
    QLabel* phys_status_ = nullptr;
    QComboBox* ps_mode_ = nullptr;
    QLabel *ps_hint_ = nullptr, *ps_status_ = nullptr, *ps_off_head_ = nullptr;
    std::array<QDoubleSpinBox*, 3> ps_off_{};    ///< the normal offsets of the free PS points
    std::array<QLabel*, 2> phys_rows_lab_{};
    QToolButton *stations_toggle_ = nullptr, *adv_toggle_ = nullptr;
    QWidget *stations_box_ = nullptr, *adv_box_ = nullptr;
    QVBoxLayout *law_layout_ = nullptr, *handles_layout_ = nullptr;
    // blade
    QSpinBox *n_blades_ = nullptr, *rows_ = nullptr, *n_body_ = nullptr, *n_edge_ = nullptr;
    QDoubleSpinBox* clustering_ = nullptr;
    QCheckBox* mirror_ = nullptr;
};

}  // namespace Designer
