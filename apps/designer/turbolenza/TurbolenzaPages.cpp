// The pre-processing pages of the TURBOlenza window (see TurbolenzaWindow.hpp).
#include "TurbolenzaWindow.hpp"

#include "ParameterPanel.hpp"
#include "PlotWidget.hpp"

#include "turbolenza/Cascade.hpp"
#include "turbolenza/Grid.hpp"
#include "turbolenza/HGridMesh.hpp"
#include "turbolenza/RunFileBladeGen.hpp"

#include <QApplication>
#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QDoubleValidator>
#include <QFont>
#include <QFormLayout>
#include <QGroupBox>
#include <QHeaderView>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QScrollArea>
#include <QSignalBlocker>
#include <QSpinBox>
#include <QSplitter>
#include <QStackedWidget>
#include <QStandardItemModel>
#include <QTabWidget>
#include <QTableWidget>
#include <QTimer>
#include <QtConcurrent/QtConcurrentRun>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <map>
#include <numbers>

namespace Designer {

using namespace BladeGen;
namespace T = BladeGen::Turbolenza;

namespace {

constexpr double kDeg = 180.0 / std::numbers::pi;

QDoubleSpinBox* dspin(QWidget* parent, double lo, double hi, int decimals, double step, const QString& suffix = {})
{
    auto* s = new QDoubleSpinBox(parent);
    s->setRange(lo, hi);
    s->setDecimals(decimals);
    s->setSingleStep(step);
    s->setKeyboardTracking(false);
    if (!suffix.isEmpty()) s->setSuffix(" " + suffix);
    s->setMinimumWidth(120);
    return s;
}

QLineEdit* sci(QWidget* parent, double v)
{
    auto* e = new QLineEdit(QString::number(v, 'g', 6), parent);
    auto* val = new QDoubleValidator(0.0, 1.0, 12, e);
    val->setNotation(QDoubleValidator::ScientificNotation);
    e->setValidator(val);
    e->setMaximumWidth(120);
    return e;
}

double sciValue(const QLineEdit* e)
{
    bool ok = false;
    const double v = e->text().toDouble(&ok);
    return ok ? v : std::numeric_limits<double>::quiet_NaN();  // refused by build_case, never repaired
}

QWidget* scrolled(QWidget* inner)
{
    auto* sa = new QScrollArea;
    sa->setWidget(inner);
    sa->setWidgetResizable(true);
    sa->setFrameShape(QFrame::NoFrame);
    return sa;
}

QLabel* help(const QString& t, QWidget* parent)
{
    auto* l = new QLabel(t, parent);
    l->setWordWrap(true);
    l->setStyleSheet("color: #444;");
    return l;
}

}  // namespace

// ── Blade ────────────────────────────────────────────────────────────────────

QWidget* TurbolenzaWindow::bladePage()
{
    auto* page = new QSplitter(Qt::Horizontal);
    auto* left = new QWidget;
    auto* v = new QVBoxLayout(left);
    v->addWidget(help("The blade section TURBOlenza solves: a COPY of one layer of the open BladeGen design. Edits here "
                      "do not change the 3-D design. The section is chord-normalized (LE (0, 0), TE (1, 0), suction "
                      "side +y); each side becomes the solver's clamped quintic B-spline.", left));
    auto* row = new QHBoxLayout;
    row->addWidget(new QLabel("Layer", left));
    layer_combo_ = new QComboBox(left);
    for (const auto& l : s_.design.layers) layer_combo_->addItem(QString::fromStdString(l.name));
    layer_combo_->setCurrentIndex(std::min(2, layer_combo_->count() - 1));
    row->addWidget(layer_combo_, 1);
    auto* take = new QPushButton("Take from layer", left);
    take->setToolTip("copy this layer of the open design (profile, stagger, 2-D solidity) into TURBOlenza");
    row->addWidget(take);
    v->addLayout(row);
    connect(take, &QPushButton::clicked, this, [this] { takeLayer(layer_combo_->currentIndex()); });

    auto* mrow = new QHBoxLayout;
    mrow->addWidget(new QLabel("construction:", left));
    method_ = new QComboBox(left);
    method_->addItems({"NACA 65", "Custom", "NACA 65 + Custom"});
    mrow->addWidget(method_, 1);
    v->addLayout(mrow);
    connect(method_, &QComboBox::currentIndexChanged, this, [this](int i) {
        if (syncing_ || i < 0) return;
        layer_.method = static_cast<Design::Method>(i);
        bladeChanged();
    });

    naca_box_ = new QGroupBox("NACA 65-(Cl0 A10) t/c", left);
    auto* nl = new QVBoxLayout(naca_box_);
    cl0_ = new Knob("Cl0 (A10 mean line)", 0.0, 2.5, 3, naca_box_);
    tc_ = new Knob("t_max / c", 0.02, 0.20, 4, naca_box_);
    nl->addWidget(cl0_);
    nl->addWidget(tc_);
    auto* vr = new QHBoxLayout;
    vr->addWidget(new QLabel("variant:", naca_box_));
    variant_ = new QComboBox(naca_box_);
    variant_->addItems({"kovach_sandercock", "emery_base", "herrig_round_te"});
    vr->addWidget(variant_, 1);
    nl->addLayout(vr);
    te_r_ = makeTeRadiusCombo(naca_box_);
    te_r_->setVisible(false);
    nl->addWidget(te_r_);
    fit_button_ = new QPushButton("Fit custom parameters to this NACA 65 section", naca_box_);
    nl->addWidget(fit_button_);
    v->addWidget(naca_box_);
    connect(cl0_, &Knob::changed, this, [this](double x) {
        layer_.naca.cl0 = x;
        bladeChanged();
    });
    connect(tc_, &Knob::changed, this, [this](double x) {
        layer_.naca.t_max_over_c = x;
        bladeChanged();
    });
    connect(variant_, &QComboBox::currentTextChanged, this, [this](const QString& t) {
        if (syncing_) return;
        layer_.naca.variant = Naca::variant_from_string(t.toStdString());
        te_r_->setVisible(layer_.naca.variant == Naca::Variant::HerrigRoundTe);
        bladeChanged();
    });
    connect(te_r_, &QComboBox::activated, this, [this](int i) {
        layer_.naca.te_radius = teRadiusOf(te_r_, i);
        bladeChanged();
    });
    connect(fit_button_, &QPushButton::clicked, this, [this] {
        QApplication::setOverrideCursor(Qt::WaitCursor);
        try {
            Design::fit_layer(layer_, ev_);
        } catch (const std::exception& e) {
            status_->setText(QString("fit failed: %1").arg(e.what()));
        }
        QApplication::restoreOverrideCursor();
        syncBlade();
        bladeChanged();
    });

    custom_box_ = new QGroupBox("Custom profile parameters", left);
    auto* cl = new QVBoxLayout(custom_box_);
    auto* tabs = new QTabWidget(custom_box_);
    std::map<std::string, QVBoxLayout*> fam;
    const std::map<std::string, QString> short_name = {{"Leading edge", "LE"}, {"Trailing edge", "TE"}, {"Suction side", "SS"},
                                                       {"Thickness distribution", "Thickness"}, {"Pressure side", "PS"}};
    for (const auto& info : Profile::param_table()) {
        if (!fam.count(info.family)) {
            auto* p = new QWidget(tabs);
            auto* pl = new QVBoxLayout(p);
            fam[info.family] = pl;
            const auto it = short_name.find(info.family);
            tabs->addTab(p, it != short_name.end() ? it->second : QString::fromStdString(info.family));
        }
        auto* k = new Knob(QString::fromStdString(info.label), info.lo, info.hi, 4, custom_box_, QString::fromStdString(info.name));
        fam[info.family]->addWidget(k);
        custom_.emplace_back(info.name, k);
        connect(k, &Knob::changed, this, [this, name = info.name](double x) {
            Profile::set_param(layer_.custom, name, x);
            bladeChanged();
        });
    }
    if (fam.count("Pressure side"))
        for (int i = 0; i < 3; ++i) {
            auto* k = new Knob(QString("free PS point %1: m'").arg(i + 1), 0.02, 0.98, 4, custom_box_, "ps.mprime_ctrl");
            fam["Pressure side"]->addWidget(k);
            ps_ctrl_.push_back(k);
            connect(k, &Knob::changed, this, [this, i](double x) {
                auto& c = layer_.custom.ps.mprime_ctrl;
                if (static_cast<std::size_t>(i) < c.size()) c[static_cast<std::size_t>(i)] = x;
                bladeChanged();
            });
        }
    auto* conn = new QWidget(tabs);
    auto* cn = new QVBoxLayout(conn);
    connector_ = new QComboBox(conn);
    connector_->addItems({"Fair", "C2Parametric", "G2Legacy"});
    cn->addWidget(new QLabel("edge connectors", conn));
    cn->addWidget(connector_);
    enforce_c1_ = new QCheckBox("thickness: derive shape_te so |dt/dξ| matches at the peak", conn);
    cn->addWidget(enforce_c1_);
    cn->addStretch(1);
    tabs->addTab(conn, "Connector");
    for (auto& [f, lay] : fam) lay->addStretch(1);
    connect(connector_, &QComboBox::currentTextChanged, this, [this](const QString& t) {
        if (syncing_) return;
        layer_.custom.connector = Profile::connector_mode_from_string(t.toStdString());
        bladeChanged();
    });
    connect(enforce_c1_, &QCheckBox::toggled, this, [this](bool on) {
        if (syncing_) return;
        layer_.custom.thickness.enforce_c1 = on;
        bladeChanged();
    });
    cl->addWidget(tabs);
    v->addWidget(custom_box_);
    blade_info_ = new QLabel(left);
    blade_info_->setWordWrap(true);
    blade_info_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    v->addWidget(blade_info_);
    v->addStretch(1);
    page->addWidget(scrolled(left));
    profile_plot_ = new PlotWidget(page);
    page->addWidget(profile_plot_);
    page->setStretchFactor(0, 2);
    page->setStretchFactor(1, 3);
    profile_timer_ = new QTimer(this);
    profile_timer_->setSingleShot(true);
    profile_timer_->setInterval(120);
    connect(profile_timer_, &QTimer::timeout, this, [this] { refreshProfile(); });
    return page;
}

void TurbolenzaWindow::syncBlade()
{
    syncing_ = true;
    method_->setCurrentIndex(static_cast<int>(layer_.method));
    cl0_->setValue(layer_.naca.cl0);
    tc_->setValue(layer_.naca.t_max_over_c);
    variant_->setCurrentText(QString::fromStdString(Naca::to_string(layer_.naca.variant)));
    setTeRadiusCombo(te_r_, layer_.naca.te_radius);
    te_r_->setVisible(layer_.naca.variant == Naca::Variant::HerrigRoundTe);
    for (auto& [name, k] : custom_) k->setValue(Profile::get_param(layer_.custom, name));
    for (std::size_t i = 0; i < ps_ctrl_.size(); ++i) {
        ps_ctrl_[i]->setEnabled(i < layer_.custom.ps.mprime_ctrl.size());
        if (i < layer_.custom.ps.mprime_ctrl.size()) ps_ctrl_[i]->setValue(layer_.custom.ps.mprime_ctrl[i]);
    }
    connector_->setCurrentText(QString::fromStdString(Profile::to_string(layer_.custom.connector)));
    enforce_c1_->setChecked(layer_.custom.thickness.enforce_c1);
    updateBladeEnabled();
    syncing_ = false;
}

void TurbolenzaWindow::updateBladeEnabled()
{
    naca_box_->setEnabled(layer_.method != Design::Method::Custom);
    fit_button_->setEnabled(layer_.method == Design::Method::Naca65Custom);
    custom_box_->setEnabled(layer_.uses_custom());
}

void TurbolenzaWindow::bladeChanged()
{
    if (syncing_) return;
    section_.reset();
    section_error_.clear();
    stream_.reset();
    stream_error_.clear();
    cascade_.reset();
    mesh_case_.reset();
    updateBladeEnabled();
    profile_timer_->start();
    cascade_timer_->start();
    schedulePreview();  // the H-grid's preview and station readouts follow the section
}

void TurbolenzaWindow::refreshProfile()
{
    try {
        const auto sec = ev_.section(layer_, Design::MeshOptions{});
        const auto& cam = sec->camber;
        Tl::drawProfile(profile_plot_, *sec, QString("Layer %1 (copy): %2").arg(QString::fromStdString(layer_.name), QString::fromStdString(sec->designation)));
        profile_plot_->setBadge({});
        QString t = QString("<b>%1</b><br>LE radius %2 c, TE radius %3 c, t_max %4 c at x/c %5<br>camber line angles: LE %6°, TE %7°")
                        .arg(QString::fromStdString(sec->designation))
                        .arg(sec->le_radius, 0, 'g', 5)
                        .arg(sec->te_radius, 0, 'g', 5)
                        .arg(cam.max_thickness, 0, 'f', 5)
                        .arg(cam.max_thickness_x, 0, 'f', 4)
                        .arg(cam.angle_deg.front(), 0, 'f', 3)
                        .arg(-cam.angle_deg.back(), 0, 'f', 3);
        if (sec->te_point_x != 1.0)
            t += QString("<br>TE point at x = %1 c_nom: the section's chord (LE → TE point) is %1 nominal chords; the "
                         "Cascade page's chord and solidity are nominal, the solver's are %1 times them")
                     .arg(sec->te_point_x, 0, 'f', 7);
        if (sec->equivalent_arc_deg)
            t += QString("<br>equivalent circular arc (Aungier Eq. 4-6, TURBOlenza's χ): χ_LE = χ_TE = %1°").arg((*sec->equivalent_arc_deg)[0], 0, 'f', 4);
        else
            t += "<br>TURBOlenza's χ_LE, χ_TE: the camber line angles above";
        if (section_)
            t += QString("<br>solver curves: SS %1 / PS %2 control points, max fit residual %3 / %4 c")
                     .arg(fit_.suction.control_points)
                     .arg(fit_.pressure.control_points)
                     .arg(fit_.suction.max_residual, 0, 'e', 2)
                     .arg(fit_.pressure.max_residual, 0, 'e', 2);
        blade_info_->setText(t);
    } catch (const std::exception& e) {
        profile_plot_->setSeries({});
        profile_plot_->setBadge({QString("the profile cannot be built: %1").arg(e.what()), 2});
        profile_plot_->commit(true);
        blade_info_->setText(QString("<span style='color:#b00'>%1</span>").arg(e.what()));
    }
}

// ── Cascade ──────────────────────────────────────────────────────────────────

QWidget* TurbolenzaWindow::cascadePage()
{
    const T::CaseSettings d;
    auto* page = new QSplitter(Qt::Horizontal);
    auto* left = new QWidget;
    auto* v = new QVBoxLayout(left);
    v->addWidget(help("The cascade of the blade section and the far-inlet state (planar, or on the BladeGen layer's "
                      "stream surface, stationary or rotating). The pitch, the angle of attack and the "
                      "blade angles are derived, never entered.", left));
    auto* g = new QGroupBox("Cascade", left);
    auto* f = new QFormLayout(g);
    chord_ = dspin(g, 1e-4, 100.0, 5, 0.01, "m");
    solidity_ = dspin(g, 0.05, 10.0, 4, 0.01);
    stagger_ = dspin(g, -85.0, 85.0, 3, 0.5, "deg");
    const QString nominal_tip =
        "Nominal values, the ones you give: the chord of the section's tables (0 .. 100 % c) and sigma = c_nom / s. The "
        "pitch s = c_nom / sigma_nom is kept. For every section but NACA 65 herrig_round_te 0.15 % the solver uses them "
        "unchanged. herrig_round_te 0.15 % (Report 1368 Table I) ends at x = 1.0014876 c_nom (its TE point), so the solver "
        "uses c = 1.0014876 c_nom and sigma = c / s = 1.0014876 sigma_nom (shown below, read-only; applied once, from these "
        "fields). Assumed, not confirmed: a chord from the literature for that section (Dunavant's 0.127 m) is the nominal "
        "0 .. 100 % chord, not the LE-to-TE-point length.";
    chord_->setToolTip(nominal_tip);
    solidity_->setToolTip(nominal_tip);
    chord_eff_ = new QLabel(g);
    chord_eff_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    chord_eff_->setToolTip(nominal_tip);
    f->addRow("chord c_nom (nominal)", chord_);
    f->addRow("solidity σ_nom = c_nom / s (nominal)", solidity_);
    f->addRow("solver (corrected, read-only)", chord_eff_);
    f->addRow("stagger γ (from axial)", stagger_);
    v->addWidget(g);
    auto* fl = new QGroupBox("Inlet flow and gas", left);
    auto* ff = new QFormLayout(fl);
    beta1_ = dspin(fl, -85.0, 85.0, 3, 0.5, "deg");
    mach_given_ = new QCheckBox("inlet Mach number M1", fl);
    mach1_ = dspin(fl, 0.0, 0.999, 4, 0.01);
    mdot_given_ = new QCheckBox("mass flow override ṁ' [kg/(m s)]", fl);
    mdot_ = dspin(fl, 0.0, 1e7, 6, 1.0);
    pt_ = dspin(fl, 1.0, 1e8, 2, 100.0, "Pa");
    tt_ = dspin(fl, 1.0, 5000.0, 3, 1.0, "K");
    gamma_ = dspin(fl, 1.01, 2.0, 4, 0.01);
    gas_r_ = dspin(fl, 1.0, 1e5, 3, 1.0, "J/(kg K)");
    omega_ = dspin(fl, -1e6, 1e6, 3, 1.0, "rad/s");
    omega_->setToolTip("derived: 0 for a stationary row, -2 pi rpm / 60 for a rotating one (Aungier's omega, "
                       "positive toward +theta)");
    omega_->setEnabled(false);
    ff->addRow("inlet flow angle β1 (from axial, + toward +y)", beta1_);
    ff->addRow(mach_given_, mach1_);
    ff->addRow(mdot_given_, mdot_);
    ff->addRow("inlet total pressure Pt", pt_);
    ff->addRow("inlet total temperature Tt", tt_);
    ff->addRow("ratio of specific heats γ", gamma_);
    ff->addRow("gas constant R", gas_r_);
    ff->addRow("rotation ω (derived)", omega_);
    v->addWidget(fl);
    // not in v1: the stream surface the blade lies on, and the row's motion
    auto* sg = new QGroupBox("Stream surface and row", left);
    auto* sf = new QFormLayout(sg);
    surface_ = new QComboBox(sg);
    surface_->addItem("planar cascade (chord, solidity, stagger; r = b = 1)");
    surface_->addItem("the BladeGen layer's stream surface: r(m), b(m)");
    surface_->setToolTip("Layer: the section as BladeGen places it on its stream surface (the stagger above is BladeGen's "
                         "stagger in (m', theta), the pitch 2 pi r_LE / N); r(m) from the layer streamline, b(m) the "
                         "normal spacing of BladeGen's streamline family (our model), 1 at the far inlet");
    row_ = new QComboBox(sg);
    row_->addItem("stationary (beta1, M1 relative)");
    row_->addItem("rotating (rpm, alpha1, M1 absolute, P0, T0)");
    rpm_ = dspin(sg, -2e5, 2e5, 1, 100.0, "rpm");
    rpm_->setToolTip("> 0 moves the blades toward -theta (their pressure sides lead): a compressor rotor; with alpha1 = 0 "
                     "it gives beta1 > 0");
    alpha1_ = dspin(sg, -85.0, 85.0, 3, 0.5, "deg");
    alpha1_->setToolTip("absolute inlet flow angle from the meridional direction, + toward +theta (0: axial, no swirl; "
                        "pre-swirl with the rotation of rpm > 0 is negative)");
    mach_abs_ = dspin(sg, 0.01, 0.99, 4, 0.01);
    rpm_->setValue(d.rpm);
    alpha1_->setValue(d.inlet_absolute_flow_angle_deg);
    mach_abs_->setValue(d.inlet_absolute_mach);
    triangle_info_ = new QLabel(sg);
    triangle_info_->setWordWrap(true);
    triangle_info_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    sf->addRow("stream surface", surface_);
    sf->addRow("row", row_);
    sf->addRow("rotation speed", rpm_);
    sf->addRow("absolute inlet angle α1", alpha1_);
    sf->addRow("absolute inlet Mach number M1", mach_abs_);
    sf->addRow(triangle_info_);
    v->addWidget(sg);
    auto* rg = new QGroupBox("Reynolds number (sets Pt; the tunnel holds Pt and Tt)", left);
    auto* rf = new QFormLayout(rg);
    re_ref_ = dspin(rg, 1e3, 1e10, 0, 10000.0);
    re_ref_->setValue(550000.0);
    m_ref_ = dspin(rg, 0.01, 0.99, 4, 0.01);
    m_ref_->setValue(0.30);
    auto* re_button = new QPushButton("Set P0 from a reference Reynolds number", rg);
    re_button->setToolTip("Re = rho1 W1 c / mu(T1) at the reference Mach number (chord-based, the inlet state, Sutherland at "
                          "the inlet static temperature, Tt as given): solved for Pt");
    re_info_ = new QLabel(rg);
    re_info_->setWordWrap(true);
    re_info_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    rf->addRow("reference Re (chord)", re_ref_);
    rf->addRow("at the Mach number", m_ref_);
    rf->addRow(re_button);
    rf->addRow(re_info_);
    v->addWidget(rg);
    connect(re_button, &QPushButton::clicked, this, [this] { setP0FromReynolds(); });
    derived_ = new QLabel(left);
    derived_->setWordWrap(true);
    derived_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    v->addWidget(derived_);
    v->addStretch(1);
    // defaults: CaseSettings (v1 run_full_solver.py)
    chord_->setValue(d.chord);
    solidity_->setValue(d.solidity);
    stagger_->setValue(d.stagger_deg);
    beta1_->setValue(d.inlet_flow_angle_deg);
    mach_given_->setChecked(d.inlet_mach.has_value());
    mach1_->setValue(d.inlet_mach.value_or(0.5));
    mdot_given_->setChecked(d.mass_flow_per_depth_override.has_value());
    mdot_->setValue(d.mass_flow_per_depth_override.value_or(0.0));
    pt_->setValue(d.inlet_total_pressure);
    tt_->setValue(d.inlet_total_temperature);
    gamma_->setValue(d.gamma);
    gas_r_->setValue(d.gas_constant);
    omega_->setValue(d.omega);
    mach1_->setEnabled(mach_given_->isChecked());
    mdot_->setEnabled(mdot_given_->isChecked());
    page->addWidget(scrolled(left));
    auto* right = new QSplitter(Qt::Vertical, page);
    cascade_plot_ = new PlotWidget(right);
    sheet_plot_ = new PlotWidget(right);
    triangle_plot_ = new PlotWidget(right);
    right->addWidget(cascade_plot_);
    right->addWidget(sheet_plot_);
    right->addWidget(triangle_plot_);
    right->setStretchFactor(0, 4);
    right->setStretchFactor(1, 2);
    right->setStretchFactor(2, 2);
    page->addWidget(right);
    page->setStretchFactor(0, 2);
    page->setStretchFactor(1, 3);
    cascade_timer_ = new QTimer(this);
    cascade_timer_->setSingleShot(true);
    cascade_timer_->setInterval(150);
    connect(cascade_timer_, &QTimer::timeout, this, [this] {
        if (stack_->currentIndex() == 1) refreshCascade();
    });
    auto stale = [this] {
        cascade_.reset();
        mesh_case_.reset();
        cascade_timer_->start();
        schedulePreview();  // the H-grid's preview follows the cascade and the inlet angle
    };
    for (auto* s : {chord_, solidity_, stagger_, beta1_, mach1_, mdot_, pt_, tt_, gamma_, gas_r_, omega_, rpm_, alpha1_, mach_abs_})
        connect(s, &QDoubleSpinBox::valueChanged, this, stale);
    // the placement on the stream surface depends on the stagger (BladeGen's, in layer mode)
    connect(stagger_, &QDoubleSpinBox::valueChanged, this, [this] {
        stream_.reset();
        stream_error_.clear();
    });
    connect(surface_, &QComboBox::currentIndexChanged, this, [this, stale] {
        updateRowEnabled();
        stale();
    });
    connect(row_, &QComboBox::currentIndexChanged, this, [this, stale] {
        updateRowEnabled();
        stale();
    });
    connect(mach_given_, &QCheckBox::toggled, this, [this, stale](bool on) {
        mach1_->setEnabled(on);
        stale();
    });
    connect(mdot_given_, &QCheckBox::toggled, this, [this, stale](bool on) {
        mdot_->setEnabled(on);
        stale();
    });
    updateRowEnabled();
    return page;
}

void TurbolenzaWindow::setP0FromReynolds()
{
    try {
        const T::SutherlandLaw air;
        const double c_ref = nominalChord().chord();  // the solver's planar chord (c_nom unless herrig_round_te 0.15 %)
        const double P0 = T::total_pressure_for_reynolds(re_ref_->value(), m_ref_->value(), tt_->value(), c_ref,
                                                         gamma_->value(), gas_r_->value(), air);
        pt_->setValue(P0);
        QString t = QString("Pt = %1 Pa gives Re = %2 at M = %3").arg(P0, 0, 'f', 2).arg(re_ref_->value(), 0, 'g', 7).arg(m_ref_->value());
        if (mach_given_->isChecked())
            t += QString("; at the case's M1 = %1: Re = %2")
                     .arg(mach1_->value())
                     .arg(T::chord_reynolds_number(mach1_->value(), pt_->value(), tt_->value(), c_ref, gamma_->value(),
                                                   gas_r_->value(), air),
                          0, 'g', 7);
        re_info_->setText(t);
    } catch (const std::exception& e) {
        re_info_->setText(QString("<span style='color:#b00'>%1</span>").arg(e.what()));
    }
}

T::NominalChord TurbolenzaWindow::nominalChord() const
{
    return {chord_->value(), solidity_->value(), T::nominal_chord_factor(layer_, ev_)};
}

void TurbolenzaWindow::setCascadeDefaults(double stagger_deg, double solidity)
{
    stagger_->setValue(stagger_deg);
    solidity_->setValue(solidity);
}

bool TurbolenzaWindow::layerMode() const { return surface_ && surface_->currentIndex() == 1; }
bool TurbolenzaWindow::rotatingRow() const { return row_ && row_->currentIndex() == 1; }

void TurbolenzaWindow::updateRowEnabled()
{
    const bool layer = layerMode(), rot = rotatingRow();
    chord_->setEnabled(!layer);  // the layer's chord and pitch are BladeGen's
    solidity_->setEnabled(!layer);
    beta1_->setEnabled(!rot);    // derived from the triangle
    mach_given_->setEnabled(!rot);
    mach1_->setEnabled(!rot && mach_given_->isChecked());
    for (auto* w : {rpm_, alpha1_, mach_abs_}) w->setEnabled(rot);
    sheet_plot_->setVisible(layer);
    triangle_plot_->setVisible(rot);
}

const T::StreamSurfaceBlade* TurbolenzaWindow::streamBlade()
{
    if (!stream_ && stream_error_.isEmpty()) {
        QApplication::setOverrideCursor(Qt::WaitCursor);
        try {
            Design::Layer l = layer_;  // the window's copy, at the Cascade page's stagger
            l.stagger_deg = stagger_->value();
            stream_ = T::stream_surface_blade(s_.design, source_layer_, l, ev_);
        } catch (const std::exception& e) {
            stream_error_ = e.what();
        }
        QApplication::restoreOverrideCursor();
    }
    return stream_ ? &*stream_ : nullptr;
}

std::optional<TurbolenzaWindow::CaseInput> TurbolenzaWindow::caseInput(QString& error)
{
    const auto* sec = section();
    if (!sec) {
        error = "the section cannot be built: " + section_error_;
        return std::nullopt;
    }
    CaseInput in{*sec, std::nullopt};
    if (layerMode()) {
        const auto* b = streamBlade();
        if (!b) {
            error = "the blade cannot be placed on its stream surface: " + stream_error_;
            return std::nullopt;
        }
        in.stream = *b;
    }
    return in;
}

// omega is derived on the cascade page (from rpm, or 0): set it without the "stale" slot, which would destroy
// the cascade this refresh is drawing (a heap use-after-free found by ASan); the cascade does not depend on
// omega, the mesh case does
void TurbolenzaWindow::setDerivedOmega(double omega)
{
    if (omega_->value() == omega) return;
    {
        const QSignalBlocker block(omega_);
        omega_->setValue(omega);
    }
    mesh_case_.reset();
}

void TurbolenzaWindow::refreshCascade()
{
    if (layerMode()) {  // not in v1: the blade on the layer's stream surface
        chord_eff_->setText("the placed blade's (stream surface): no nominal-chord correction");
        const auto* b = streamBlade();
        QString t = "<b>derived (the BladeGen layer on its stream surface)</b>";
        if (!b) {
            derived_->setText(t + QString("<br><span style='color:#b00'>%1</span>").arg(stream_error_));
            return;
        }
        try {
            if (!cascade_) cascade_ = T::make_cascade(*b);
            const auto& c = *cascade_;
            const double up = ext_up_ ? ext_up_->value() : 1.0, down = ext_down_ ? ext_down_->value() : 1.0;
            const double m_te = c.active.trailing_edge_point.m;
            const T::StreamSheet& sh = *b->sheet;
            const double m_lo = std::max(sh.m_front(), -up), m_hi = std::min(sh.m_back(), m_te + down);
            double beta1 = beta1_->value();
            QString tri;
            if (rotatingRow()) {
                const T::PerfectGas gas(gamma_->value(), gas_r_->value());
                const T::VelocityTriangle v = T::velocity_triangle(rpm_->value(), alpha1_->value(), mach_abs_->value(),
                                                                   pt_->value(), tt_->value(), gas, b->chord * sh.radius(m_lo));
                beta1 = v.beta * kDeg;
                setDerivedOmega(v.omega);
                tri = QString("U = ω r_in = %1 m/s, C = %2, C_m = %3, C_θ = %4 m/s<br>W_θ = C_θ - U = %5 m/s, β1 = %6°, "
                              "M1_rel = %7<br>rothalpy I = cp T0 - U C_θ = %8 J/kg (r_in at the nominal far inlet)")
                          .arg(v.U, 0, 'f', 3)
                          .arg(v.C, 0, 'f', 3)
                          .arg(v.C_m, 0, 'f', 3)
                          .arg(v.C_theta, 0, 'f', 3)
                          .arg(v.W_theta, 0, 'f', 3)
                          .arg(beta1, 0, 'f', 4)
                          .arg(v.mach_relative, 0, 'f', 4)
                          .arg(v.rothalpy, 0, 'f', 2);
                Tl::drawVelocityTriangle(triangle_plot_, v);
            } else {
                setDerivedOmega(0.0);
                tri = "stationary row: β1 and M1 as entered (relative = absolute)";
            }
            triangle_info_->setText(tri);
            t += QString("<br>%1, N = %2 blades<br>chord c = %3 m (in (m, r_LE θ)), pitch r_LE 2π/N = %4 m, σ = %5"
                         "<br>stagger in (m, r_LE θ) %6° (BladeGen's %7° in (m', θ))<br>r_LE %8 m, r_TE %9 m, "
                         "b far exit / far inlet %10")
                     .arg(QString::fromStdString(b->source))
                     .arg(b->n_blades)
                     .arg(b->chord, 0, 'g', 7)
                     .arg(b->chord / b->solidity, 0, 'g', 7)
                     .arg(b->solidity, 0, 'f', 5)
                     .arg(b->stagger_deg, 0, 'f', 4)
                     .arg(b->layer_stagger_deg, 0, 'f', 4)
                     .arg(b->r_le, 0, 'g', 6)
                     .arg(b->r_te, 0, 'g', 6)
                     .arg(sh.thickness(m_hi) / sh.thickness(m_lo), 0, 'f', 5);
            t += QString("<br>κ_LE %1°, κ_TE %2° (the true blade angles)<br>incidence β1 - κ_LE = %3°")
                     .arg(c.kappa_le * kDeg, 0, 'f', 4)
                     .arg(c.kappa_te * kDeg, 0, 'f', 4)
                     .arg(beta1 - c.kappa_le * kDeg, 0, 'f', 4);
            derived_->setText(t);
            Tl::drawCascade(cascade_plot_, c, beta1);
            cascade_plot_->setBadge({});
            Tl::drawStreamSheet(sheet_plot_, sh, m_lo, m_hi, m_te);
        } catch (const std::exception& e) {
            derived_->setText(t + QString("<br><span style='color:#b00'>%1</span>").arg(e.what()));
            cascade_plot_->setBadge({QString("the cascade cannot be built: %1").arg(e.what()), 2});
            cascade_plot_->update();
        }
        return;
    }
    triangle_info_->setText(rotatingRow() ? "<span style='color:#b00'>a rotating row needs the BladeGen layer's stream "
                                            "surface (its radius)</span>"
                                          : "");
    setDerivedOmega(0.0);
    const auto* sec = section();
    const double b1 = beta1_->value(), gam = stagger_->value();
    if (!sec) {
        chord_eff_->setText("—");
        derived_->setText(QString("<b>derived</b><br>angle of attack β1 - γ = %1°<br><span style='color:#b00'>the section cannot be "
                                  "built: %2</span>").arg(b1 - gam, 0, 'f', 4).arg(section_error_));
        return;
    }
    QString t;
    try {
        // the solver's chord and solidity: derived from the nominal fields on every refresh, never written back
        const auto nc = nominalChord();
        chord_eff_->setText(QString("c = %1 m, σ = %2 (factor te_point_x = %3)")
                                .arg(nc.chord(), 0, 'g', 9)
                                .arg(nc.solidity(), 0, 'g', 9)
                                .arg(nc.factor, 0, 'g', 9));
        t = QString("<b>derived</b><br>pitch s = c_nom / σ_nom = c / σ = %1 m<br>angle of attack β1 - γ = %2°").arg(nc.pitch(), 0, 'g', 7).arg(b1 - gam, 0, 'f', 4);
        if (!cascade_) cascade_ = T::make_cascade(*sec, nc.solidity(), gam);
        const auto& c = *cascade_;
        t += QString("<br>χ_LE %1°, χ_TE %2° (camber %3°)<br>κ_LE = γ + χ_LE = %4°, κ_TE = γ - χ_TE = %5°"
                     "<br>incidence β1 - κ_LE = %6°<br>throat o/s = %7, o/c = %8")
                 .arg(c.chi_le * kDeg, 0, 'f', 4)
                 .arg(c.chi_te * kDeg, 0, 'f', 4)
                 .arg(c.camber_angle * kDeg, 0, 'f', 4)
                 .arg(c.kappa_le * kDeg, 0, 'f', 4)
                 .arg(c.kappa_te * kDeg, 0, 'f', 4)
                 .arg(b1 - c.kappa_le * kDeg, 0, 'f', 4)
                 .arg(c.throat_over_pitch, 0, 'f', 5)
                 .arg(c.throat_over_chord, 0, 'f', 5);
        derived_->setText(t);
        Tl::drawCascade(cascade_plot_, c, b1);
        cascade_plot_->setBadge({});
    } catch (const std::exception& e) {
        derived_->setText(t + QString("<br><span style='color:#b00'>%1</span>").arg(e.what()));
        cascade_plot_->setBadge({QString("the cascade cannot be built: %1").arg(e.what()), 2});
        cascade_plot_->update();
    }
}

// ── Mesh ─────────────────────────────────────────────────────────────────────

QWidget* TurbolenzaWindow::meshPage()
{
    const T::CaseSettings d;
    auto* page = new QSplitter(Qt::Horizontal);
    auto* left = new QWidget;
    auto* v = new QVBoxLayout(left);
    v->addWidget(help("The (m, η) grid of one passage (Aungier 2003 Secs. 5.2, 5.3): constant Δm and Δη; the first and "
                      "last blade stations lie inside the passage, one node on each surface (Fig. 5-5). A standard "
                      "level is chosen from the geometry; an explicit n_passage must be admissible. The ENIGMAgrid "
                      "H-grid family (not Aungier's) is solved by the general solver, its Kutta condition at the fixed "
                      "column x_K; its preview follows every change of its controls (no solve).", left));
    // not in v1: the grid family; the ENIGMAgrid H-grid runs the general solver (Case.hpp GridFamily)
    auto* fam = new QGroupBox("Grid family", left);
    auto* ff = new QFormLayout(fam);
    family_ = new QComboBox(fam);
    family_->addItem("Aungier (m, η) grid: standard levels");
    family_->addItem("Aungier (m, η) grid: explicit n_passage x n_eta");
    family_->addItem("ENIGMAgrid H-grid (general solver)");
    family_->setToolTip("Aungier: the sheared (m, η) grid and the Aungier solver (unchanged). ENIGMAgrid H-grid: the "
                        "H-grid ported from ENIGMAgrid (planar cascade), clustered, with the Kutta column at the fixed "
                        "x_K on every level; run_case then uses the general solver, and the downstream periodic lines "
                        "follow β_out during the Kutta loop. Inviscid, wall-speed Kutta, planar and stationary only.");
    ff->addRow("family", family_);
    v->addWidget(fam);
    auto* g = new QGroupBox("Aungier grid", left);
    aungier_box_ = g;
    auto* f = new QFormLayout(g);
    level_ = new QComboBox(g);
    for (const char* l : T::kGridLevels) level_->addItem(l);
    level_->addItem("explicit (n_passage x n_eta)");
    level_->setCurrentText(QString::fromStdString(d.grid_level.value_or("medium")));
    n_passage_ = new QSpinBox(g);
    n_passage_->setRange(2, 5000);
    n_passage_->setValue(45);
    n_eta_ = new QSpinBox(g);
    n_eta_->setRange(3, 2000);
    n_eta_->setValue(21);
    ext_up_ = dspin(g, 0.01, 50.0, 3, 0.1, "chords");
    ext_down_ = dspin(g, 0.01, 50.0, 3, 0.1, "chords");
    ext_up_->setValue(d.upstream_extension_chords);
    ext_down_->setValue(d.downstream_extension_chords);
    edge_nodes_ = new QComboBox(g);
    edge_nodes_->addItem("inside the passage (Aungier, default)");
    edge_nodes_->addItem("on the LE and TE (touching, Fig. 5-5, experiment)");
    edge_nodes_->setCurrentIndex(d.edge_nodes == T::EdgeNodes::Touching ? 1 : 0);
    edge_nodes_->setToolTip("Inside: the first and last blade stations lie inside the passage, one node on each surface "
                            "(Aungier 2003 Fig. 5-5, recommended). Touching: they pass through the nose tip and the tail "
                            "end, both wall nodes on that point, the side lines ending there; Aungier reports that this "
                            "layout can cause local numerical instability.");
    f->addRow("grid level", level_);
    f->addRow("First / last blade nodes", edge_nodes_);
    f->addRow("n_passage (cells LE -> TE)", n_passage_);
    f->addRow("n_eta (nodes across)", n_eta_);
    ff->addRow("upstream extension", ext_up_);
    ff->addRow("downstream extension", ext_down_);
    v->addWidget(g);
    // the ENIGMAgrid H-grid's knobs (HGridMesh.hpp HGridSettings, level 0; the level scales them)
    const T::HGridSettings hd;
    hgrid_box_ = new QGroupBox("ENIGMAgrid H-grid", left);
    auto* hf = new QFormLayout(hgrid_box_);
    auto ispin = [&](int lo, int hi, int value) {
        auto* sp = new QSpinBox(hgrid_box_);
        sp->setRange(lo, hi);
        sp->setValue(value);
        sp->setKeyboardTracking(false);
        return sp;
    };
    hg_layout_ = new QComboBox(hgrid_box_);
    hg_layout_->addItem("inside the passage (Aungier Fig. 5-5, default)");
    hg_layout_->addItem("touching (walls from the LE split to the TE split)");
    hg_layout_->setToolTip("Inside: the first and last blade stations x_F and x_K are columns of constant m' that cut the "
                           "suction and the pressure side at two distinct nodes inside the passage (Aungier 2003 Sec. "
                           "5.3, Fig. 5-5); the nose ahead of x_F and the tail behind x_K are outside the mesh, with a "
                           "transition cell to the periodic lines. Touching: the previous grid, both walls meeting the "
                           "periodic lines in one point at the LE and TE splits.");
    hg_up_ = ispin(3, 2000, hd.upstream_nodes);
    hg_blade_ = ispin(6, 5000, hd.blade_nodes);
    hg_down_ = ispin(3, 2000, hd.downstream_nodes);
    hg_across_ = ispin(4, 2000, hd.across_nodes);
    hg_aft_ = ispin(3, 1000, hd.aft_nodes);
    hg_level_ = ispin(0, 8, hd.level);
    hg_le_ = dspin(hgrid_box_, 1e-6, 0.5, 6, 0.0005, "c");
    hg_te_ = dspin(hgrid_box_, 1e-6, 0.5, 6, 0.0005, "c");
    hg_wall_ = dspin(hgrid_box_, 1e-6, 0.49, 6, 0.001, "pitch");
    hg_fx_ = dspin(hgrid_box_, 0.0001, 0.9999, 4, 0.005);
    hg_fcell_ = dspin(hgrid_box_, 1e-6, 0.5, 6, 0.0005, "c");
    hg_kx_ = dspin(hgrid_box_, 0.0001, 0.9999, 4, 0.005);
    hg_kcell_ = dspin(hgrid_box_, 1e-6, 0.5, 6, 0.0005, "c");
    hg_ftr_ = dspin(hgrid_box_, 1e-6, 0.5, 6, 0.005, "c");
    hg_ltr_ = dspin(hgrid_box_, 1e-6, 0.5, 6, 0.005, "c");
    hg_ftr_->setToolTip("the m' width of the transition cell from the last upstream periodic node to x_F (also the "
                        "upstream periodic line's last cell); much narrower than the blade's half thickness at x_F "
                        "makes the grid lines turn abruptly there");
    hg_ltr_->setToolTip("the m' width of the transition cell from x_K to the first downstream periodic node (also the "
                        "downstream periodic line's first cell)");
    hg_ratio_ = dspin(hgrid_box_, 1.01, 4.0, 4, 0.05);
    hg_fx_->setToolTip("x_F: the first blade station, an AXIAL fraction of the chord's axial extent (m'_F = LE_x + x_F "
                       "(TE_x - LE_x)), not x/c; the x/c of its suction- and pressure-side nodes are shown beside it");
    hg_kx_->setToolTip("x_K: the Kutta column (inside: the last blade station), an AXIAL fraction of the chord's axial "
                       "extent (m'_K = LE_x + x_K (TE_x - LE_x)), not x/c; the Kutta condition is equal wall speeds at that "
                       "column, on every level");
    hg_fcell_->setToolTip("the wall's first m' step at x_F");
    hg_kcell_->setToolTip("the m' step on both sides of the Kutta column (inside: the wall's last cell at x_K)");
    hg_aft_->setToolTip("touching: blade nodes from the Kutta column to the TE split, both included (of the blade nodes)");
    hg_level_->setToolTip("refinement level k: every count of cells times r^k, every cell size / r^k; x_F and x_K fixed");
    hg_fx_xc_ = new QLabel(hgrid_box_);
    hg_kx_xc_ = new QLabel(hgrid_box_);
    hg_limits_ = new QLabel(hgrid_box_);
    for (QLabel* l : {hg_fx_xc_, hg_kx_xc_, hg_limits_}) {
        l->setTextInteractionFlags(Qt::TextSelectableByMouse);
        l->setWordWrap(true);
    }
    hg_limits_->setToolTip("The m' range in which a column of constant m' cuts the blade at exactly one suction-side and "
                           "one pressure-side point (the section's C2 curves, split at the LE and TE points), as axial "
                           "fractions, with the x/c of the SS and PS points where the limit column cuts them. x_F and x_K "
                           "must lie strictly inside it.");
    auto withReadout = [&](QWidget* input, QLabel* readout) {
        auto* w = new QWidget(hgrid_box_);
        auto* h = new QHBoxLayout(w);
        h->setContentsMargins(0, 0, 0, 0);
        h->addWidget(input);
        h->addWidget(readout, 1);
        return w;
    };
    setHGridControls(hd);
    hf->addRow("layout", hg_layout_);
    hf->addRow("upstream nodes (inlet -> x_F / LE split)", hg_up_);
    hf->addRow("blade nodes (x_F -> x_K / LE -> TE split)", hg_blade_);
    hf->addRow("touching: Kutta column -> TE split", hg_aft_);
    hf->addRow("downstream nodes (x_K / TE split -> outlet)", hg_down_);
    hf->addRow("across nodes (j)", hg_across_);
    hf->addRow("first blade station x_F (axial)", withReadout(hg_fx_, hg_fx_xc_));
    hf->addRow("first station cell (m' step)", hg_fcell_);
    hf->addRow("transition before x_F (m' width)", hg_ftr_);
    hf->addRow("Kutta column = last station x_K (axial)", withReadout(hg_kx_, hg_kx_xc_));
    hf->addRow("Kutta column cell (m' step)", hg_kcell_);
    hf->addRow("transition after x_K (m' width)", hg_ltr_);
    hf->addRow("station limits", hg_limits_);
    hf->addRow("touching: LE cell (m' step)", hg_le_);
    hf->addRow("touching: TE cell (m' step)", hg_te_);
    hf->addRow("wall cell (across)", hg_wall_);
    hf->addRow("refinement level k", hg_level_);
    hf->addRow("refinement ratio r", hg_ratio_);
    v->addWidget(hgrid_box_);
    auto* gen = new QPushButton("Regenerate mesh", left);
    gen->setToolTip("Builds the mesh of the current settings (the H-grid's preview also follows every change of its "
                    "controls by itself)");
    gen_button_ = gen;
    v->addWidget(gen);
    mesh_error_ = new QLabel(left);
    mesh_error_->setWordWrap(true);
    mesh_error_->setStyleSheet("color: #b00;");
    mesh_error_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    v->addWidget(mesh_error_);
    mesh_info_ = new QLabel(left);
    mesh_info_->setWordWrap(true);
    mesh_info_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    v->addWidget(mesh_info_);
    v->addStretch(1);
    auto explicitGrid = [this] {
        const bool ex = level_->currentIndex() == static_cast<int>(T::kGridLevels.size());
        n_passage_->setEnabled(ex);
        n_eta_->setEnabled(ex);
        if (family_->currentIndex() != 2) {  // the family follows the level box (standard / explicit)
            const QSignalBlocker block(family_);
            family_->setCurrentIndex(ex ? 1 : 0);
        }
        mesh_case_.reset();
    };
    auto familyChanged = [this] {
        const int k = family_->currentIndex();
        const bool hgrid = k == 2;
        aungier_box_->setEnabled(!hgrid);
        hgrid_box_->setEnabled(hgrid);
        if (!hgrid) {
            const int explicit_index = static_cast<int>(T::kGridLevels.size());
            if (k == 1 && level_->currentIndex() != explicit_index) level_->setCurrentIndex(explicit_index);
            if (k == 0 && level_->currentIndex() == explicit_index) level_->setCurrentText("medium");
        }
        mesh_case_.reset();
        if (hgrid) schedulePreview();
    };
    auto layoutChanged = [this] {
        const bool inside = hg_layout_->currentIndex() == 0;
        for (QWidget* w : {static_cast<QWidget*>(hg_fx_), static_cast<QWidget*>(hg_fcell_), static_cast<QWidget*>(hg_fx_xc_),
                           static_cast<QWidget*>(hg_limits_), static_cast<QWidget*>(hg_ftr_), static_cast<QWidget*>(hg_ltr_)})
            w->setEnabled(inside);
        for (QWidget* w : {static_cast<QWidget*>(hg_le_), static_cast<QWidget*>(hg_te_), static_cast<QWidget*>(hg_aft_)})
            w->setEnabled(!inside);
    };
    connect(level_, &QComboBox::currentIndexChanged, this, explicitGrid);
    connect(family_, &QComboBox::currentIndexChanged, this, familyChanged);
    // the live preview (schedulePreview): every H-grid control, the extensions
    connect(hg_layout_, &QComboBox::currentIndexChanged, this, [this, layoutChanged] {
        layoutChanged();
        schedulePreview();
    });
    for (auto* sp : {hg_up_, hg_blade_, hg_down_, hg_across_, hg_aft_, hg_level_})
        connect(sp, &QSpinBox::valueChanged, this, [this] { schedulePreview(); });
    for (auto* sp : {hg_le_, hg_te_, hg_wall_, hg_fx_, hg_fcell_, hg_kx_, hg_kcell_, hg_ratio_, hg_ftr_, hg_ltr_})
        connect(sp, &QDoubleSpinBox::valueChanged, this, [this] { schedulePreview(); });
    preview_timer_ = new QTimer(this);
    preview_timer_->setSingleShot(true);
    preview_timer_->setInterval(250);
    connect(preview_timer_, &QTimer::timeout, this, [this] {
        if (mesh_watch_->isRunning()) {
            preview_pending_ = true;  // built when the running build finishes (meshFinished)
            return;
        }
        startMeshBuild();
    });
    layoutChanged();
    connect(edge_nodes_, &QComboBox::currentIndexChanged, this, [this] { mesh_case_.reset(); });
    explicitGrid();
    familyChanged();
    for (auto* s : {n_passage_, n_eta_}) connect(s, &QSpinBox::valueChanged, this, [this] { mesh_case_.reset(); });
    for (auto* s : {ext_up_, ext_down_})
        connect(s, &QDoubleSpinBox::valueChanged, this, [this] {
            if (family_->currentIndex() == 2) schedulePreview();  // the H-grid's inlet and outlet lines
            else mesh_case_.reset();
        });
    connect(gen, &QPushButton::clicked, this, [this] { generateMesh(); });
    mesh_watch_ = new QFutureWatcher<MeshJob>(this);
    connect(mesh_watch_, &QFutureWatcher<MeshJob>::finished, this, [this] { meshFinished(); });
    page->addWidget(scrolled(left));
    grid_plot_ = new PlotWidget(page);
    page->addWidget(grid_plot_);
    page->setStretchFactor(0, 2);
    page->setStretchFactor(1, 3);
    return page;
}

void TurbolenzaWindow::schedulePreview()
{
    if (hg_programmatic_ || syncing_ || !family_ || family_->currentIndex() != 2) return;
    ++preview_generation_;  // a build of an older generation is no longer current
    if (preview_timer_) preview_timer_->start();  // (re)start the debounce
}

void TurbolenzaWindow::setHGridControls(const T::HGridSettings& h)
{
    hg_programmatic_ = true;
    hg_layout_->setCurrentIndex(h.layout == T::HGridLayout::Touching ? 1 : 0);
    hg_up_->setValue(h.upstream_nodes);
    hg_blade_->setValue(h.blade_nodes);
    hg_down_->setValue(h.downstream_nodes);
    hg_across_->setValue(h.across_nodes);
    hg_aft_->setValue(h.aft_nodes);
    hg_level_->setValue(h.level);
    hg_le_->setValue(h.le_cell);
    hg_te_->setValue(h.te_cell);
    hg_wall_->setValue(h.wall_cell);
    hg_fx_->setValue(h.first_x);
    hg_fcell_->setValue(h.first_cell);
    hg_kx_->setValue(h.kutta_x);
    hg_kcell_->setValue(h.kutta_cell);
    hg_ftr_->setValue(h.first_transition);
    hg_ltr_->setValue(h.last_transition);
    hg_ratio_->setValue(h.refinement_ratio);
    hg_programmatic_ = false;
}

bool TurbolenzaWindow::previewBusy() const
{
    return (preview_timer_ && preview_timer_->isActive()) || mesh_watch_->isRunning() || preview_pending_;
}

void TurbolenzaWindow::startMeshBuild()
{
    preview_pending_ = false;
    const bool hgrid = family_->currentIndex() == 2;
    if (!hgrid) mesh_case_.reset();  // the H-grid keeps its last valid preview until a new one is built
    QString input_error;
    const auto input = caseInput(input_error);
    if (!input) {
        mesh_error_->setText(input_error);
        return;
    }
    ++mesh_builds_;
    // build_case (cascade + grid; a standard level searches its candidates, ~0.35 s each) runs off
    // the GUI thread; never a solve
    gen_button_->setEnabled(false);
    if (!hgrid) mesh_info_->setText("generating the mesh...");
    mesh_watch_->setFuture(QtConcurrent::run([st = settings(), in = *input, gen = preview_generation_, hgrid] {
        MeshJob j;
        j.generation = gen;
        j.hgrid = hgrid;
        j.hsettings = st.hgrid;
        if (hgrid && !in.stream) {  // the station readouts from the section's C2 curves, even if the mesh is refused
            try {
                const T::Cascade cas = T::make_cascade(in.section, st.solidity, st.stagger_deg);
                try {
                    j.limits = T::hgrid_station_limits(cas);
                } catch (const std::exception& e) {
                    j.limits_err = e.what();
                }
                j.cut_first = T::hgrid_column_cut(cas, st.hgrid.first_x);
                j.cut_last = T::hgrid_column_cut(cas, st.hgrid.kutta_x);
            } catch (const std::exception& e) {
                j.limits_err = e.what();
            }
        }
        try {
            j.c = in.stream ? T::build_case(st, *in.stream) : T::build_case(st, in.section);
        } catch (const T::GridGenerationError& e) {
            j.err = QString("GridGenerationError: %1").arg(e.what());
            for (const auto& [why, n] : e.reasons) j.err += QString("\n  %1: %2 candidate(s)").arg(QString::fromStdString(why)).arg(n);
        } catch (const T::GridTopologyError& e) {
            j.err = QString("GridTopologyError: %1").arg(e.what());
        } catch (const T::GridError& e) {
            j.err = QString("GridError: %1").arg(e.what());
        } catch (const T::CaseError& e) {
            j.err = QString("CaseError: %1").arg(e.what());
        } catch (const T::GeometryError& e) {
            j.err = QString("GeometryError: %1").arg(e.what());
        } catch (const std::exception& e) {
            j.err = QString("error: %1").arg(e.what());
        }
        return j;
    }));
}

bool TurbolenzaWindow::generateMesh(bool wait)
{
    if (mesh_watch_->isRunning()) return false;
    if (preview_timer_) preview_timer_->stop();
    ++preview_generation_;
    mesh_error_->clear();
    if (family_->currentIndex() != 2) mesh_info_->clear();
    startMeshBuild();
    if (!mesh_watch_->isRunning()) return false;
    if (!wait) return true;
    while (previewBusy() || !gen_button_->isEnabled()) QApplication::processEvents(QEventLoop::AllEvents, 50);
    // the H-grid keeps its last valid preview when refused: then this build did not succeed
    return mesh_case_.has_value() && (family_->currentIndex() != 2 || mesh_error_->text().isEmpty());
}

void TurbolenzaWindow::showStationReadouts(const MeshJob& j)
{
    auto cut = [](const std::optional<T::HGridColumnCut>& c) {
        if (!c) return QString("—");
        if (c->n_ss == 1 && c->n_ps == 1)
            return QString("SS node x/c %1, PS node x/c %2").arg(c->x_c_ss, 0, 'f', 5).arg(c->x_c_ps, 0, 'f', 5);
        return QString("<span style='color:#b00'>the column cuts the SS %1 and the PS %2 times</span>").arg(c->n_ss).arg(c->n_ps);
    };
    hg_fx_xc_->setText(cut(j.cut_first));
    hg_kx_xc_->setText(cut(j.cut_last));
    if (j.limits)
        hg_limits_->setText(QString("x_F > %1 (SS x/c %2, PS x/c %3); x_K < %4 (SS x/c %5, PS x/c %6)")
                                .arg(j.limits->first_x, 0, 'f', 6)
                                .arg(j.limits->first_x_c_ss, 0, 'f', 5)
                                .arg(j.limits->first_x_c_ps, 0, 'f', 5)
                                .arg(j.limits->last_x, 0, 'f', 6)
                                .arg(j.limits->last_x_c_ss, 0, 'f', 5)
                                .arg(j.limits->last_x_c_ps, 0, 'f', 5));
    else
        hg_limits_->setText(j.limits_err.isEmpty() ? QString("—") : "<span style='color:#b00'>" + j.limits_err.toHtmlEscaped() + "</span>");
}

void TurbolenzaWindow::meshFinished()
{
    MeshJob j = mesh_watch_->result();
    gen_button_->setEnabled(true);
    if (j.hgrid && (j.generation != preview_generation_ || preview_pending_)) {
        // a change arrived during the build: this result is no longer current; build the latest settings
        if (!(preview_timer_ && preview_timer_->isActive())) startMeshBuild();
        return;
    }
    if (j.hgrid) showStationReadouts(j);
    if (!j.c && j.hgrid && mesh_case_ && mesh_case_->hgrid) {
        // refused: keep the last valid preview, the refusal in red next to it (never clamped)
        mesh_error_->setText("Refused, the preview shows the last valid mesh: " + j.err);
        grid_plot_->setBadge({"refused: the last valid mesh is shown (" + j.err.left(160) + ")", 2});
        grid_plot_->update();
        status_->setText("H-grid refused");
        return;
    }
    mesh_error_->clear();
    mesh_info_->clear();
    if (!j.c) {
        mesh_error_->setText(j.err);
        grid_plot_->setSeries({});
        grid_plot_->setFills({});
        grid_plot_->setBadge({j.err, 2});
        grid_plot_->commit(true);
        return;
    }
    mesh_case_ = std::move(j.c);
    const auto& c = *mesh_case_;
    const auto& gr = c.grid;
    if (c.hgrid) {  // not in v1: the ENIGMAgrid H-grid (its display grid) and its summary
        const auto& h = *c.hgrid;
        Tl::drawGrid(grid_plot_, gr, h.i_kutta);
        grid_plot_->setBadge({});
        const bool inside = h.layout == T::HGridLayout::Inside;
        QString t = inside ? QString("<b>ENIGMAgrid H-grid %1 x %2 nodes</b> (i x j), level %3, blade stations inside: first "
                                     "i = %4 (x/c of its wall nodes %5 / %6), last = Kutta column i = %7 (x/c %8 / %9); "
                                     "least scaled Jacobian %10")
                                 .arg(h.ni)
                                 .arg(h.nj)
                                 .arg(h.level.level)
                                 .arg(h.i_le)
                                 .arg(h.first_x_c_lower, 0, 'f', 5)
                                 .arg(h.first_x_c_upper, 0, 'f', 5)
                                 .arg(h.i_kutta)
                                 .arg(h.kutta_x_c_lower, 0, 'f', 5)
                                 .arg(h.kutta_x_c_upper, 0, 'f', 5)
                                 .arg(h.min_scaled_jacobian, 0, 'g', 4)
                           : QString("<b>ENIGMAgrid H-grid %1 x %2 nodes</b> (i x j), level %3, touching: LE split i = %4, "
                                     "Kutta column i = %5 (x/c of its wall nodes %6 / %7), TE split i = %8; least scaled "
                                     "Jacobian %9")
                                 .arg(h.ni)
                                 .arg(h.nj)
                                 .arg(h.level.level)
                                 .arg(h.i_le)
                                 .arg(h.i_kutta)
                                 .arg(h.kutta_x_c_lower, 0, 'f', 5)
                                 .arg(h.kutta_x_c_upper, 0, 'f', 5)
                                 .arg(h.i_te)
                                 .arg(h.min_scaled_jacobian, 0, 'g', 4);
        t += inside ? "<br>The Kutta condition of the general solver is <b>equal wall speeds at the Kutta column</b>, the "
                      "last blade station; the nose ahead of x_F and the tail behind x_K are outside the mesh."
                    : "<br>The Kutta condition of the general solver is <b>equal wall speeds at the Kutta column</b>, not at "
                      "the trailing edge; the walls beyond it are meshed to the TE split.";
        t += "<pre>" + QString::fromStdString(T::format_grid_summary(c)).toHtmlEscaped() + "</pre>";
        mesh_info_->setText(t);
        status_->setText(QString("H-grid %1 x %2").arg(h.ni).arg(h.nj));
        return;
    }
    Tl::drawGrid(grid_plot_, gr);
    grid_plot_->setBadge({});
    // the edge stations: which surface each wall node lies on, and where (x/c on the blade)
    const auto& wi = gr.wall_identity;
    const auto& curves = c.cascade.active_curves;
    auto xc = [&](T::Surface s, double u) {
        if (!curves) return std::numeric_limits<double>::quiet_NaN();
        return (s == T::Surface::Suction ? curves->suction_unstaggered : curves->pressure_unstaggered).evaluate(u).m;
    };
    auto name = [](T::Surface s) { return s == T::Surface::Suction ? QString("SS") : QString("PS"); };
    QString edges;
    bool ok = !wi.stations.empty();
    const bool touching = gr.touching();
    if (touching && wi.stations.size() >= 3) {
        // the touching stations: both wall nodes on the nose tip / tail end (the point's own curve and u)
        for (int e = 0; e < 2; ++e) {
            const std::size_t b = e == 0 ? 0 : wi.stations.size() - 1;
            const auto s = gr.touching_surface[static_cast<std::size_t>(e)];
            edges += QString("<tr><td>%1 blade station i = %2</td><td colspan=2>both walls on the %3 (on %4 at x/c %5)</td>"
                             "<td><span style='color:#a60'>touching (experiment)</span></td></tr>")
                         .arg(e == 0 ? "first" : "last")
                         .arg(wi.stations[b])
                         .arg(e == 0 ? "nose tip" : "tail end")
                         .arg(name(s))
                         .arg(xc(s, gr.touching_u[static_cast<std::size_t>(e)]), 0, 'f', 5);
        }
    }
    // the stations whose walls must be one suction and one pressure node: the first and the last
    // blade station (inside), the stations next to the touching ones (touching)
    const std::size_t inner = touching && wi.stations.size() >= 3 ? 1 : 0;
    for (const std::size_t b : {inner, wi.stations.empty() ? std::size_t{0} : wi.stations.size() - 1 - inner}) {
        if (wi.stations.empty()) break;
        const bool one_each = wi.lower.surface[b] == T::Surface::Suction && wi.upper.surface[b] == T::Surface::Pressure;
        ok = ok && one_each;
        edges += QString("<tr><td>%1 blade station i = %2</td><td>lower wall on %3 at x/c %4</td><td>upper wall on %5 at x/c %6</td><td>%7</td></tr>")
                     .arg(touching ? (b == inner ? "next to the first" : "next to the last") : (b == 0 ? "first" : "last"))
                     .arg(wi.stations[b])
                     .arg(name(wi.lower.surface[b]))
                     .arg(xc(wi.lower.surface[b], wi.lower.u[b]), 0, 'f', 5)
                     .arg(name(wi.upper.surface[b]))
                     .arg(xc(wi.upper.surface[b], wi.upper.u[b]), 0, 'f', 5)
                     .arg(one_each ? "<span style='color:#080'>one node per surface</span>" : "<span style='color:#b00'>NOT one per surface</span>");
    }
    QString t = QString("<b>%1 x %2 nodes</b> (n_m x n_eta), Δm/c = %3, Δη = %4, blade stations %5 .. %6 (m_LE %7, m_TE %8)")
                    .arg(gr.n_m())
                    .arg(gr.n_eta())
                    .arg(gr.dm() / gr.chord(), 0, 'g', 6)
                    .arg(gr.deta(), 0, 'g', 6)
                    .arg(gr.first_blade_i)
                    .arg(gr.last_blade_i)
                    .arg(gr.m_le(), 0, 'f', 5)
                    .arg(gr.m_te(), 0, 'f', 5);
    t += "<table cellspacing=6>" + edges + "</table>";
    if (c.standard_info) {
        const auto& in = *c.standard_info;
        t += QString("level <b>%1</b>: %2 blade cells (target Δm/c %3), first SS / PS x/c %4 / %5, last %6 / %7, LE gap %8 c, "
                     "TE gap %9 c")
                 .arg(QString::fromStdString(in.level))
                 .arg(in.n_blade_cells)
                 .arg(in.target_dm_over_chord, 0, 'g', 5)
                 .arg(in.first_ss_x_c, 0, 'f', 5)
                 .arg(in.first_ps_x_c, 0, 'f', 5)
                 .arg(in.last_ss_x_c, 0, 'f', 5)
                 .arg(in.last_ps_x_c, 0, 'f', 5)
                 .arg(in.le_gap_over_chord, 0, 'g', 4)
                 .arg(in.te_gap_over_chord, 0, 'g', 4);
        t += QString(", cell aspect %1, actual extensions %2 / %3 chords").arg(in.cell_aspect, 0, 'g', 4).arg(in.upstream_extension_chords, 0, 'g', 5).arg(in.downstream_extension_chords, 0, 'g', 5);
        for (const auto& ch : in.checks) t += "<br>· " + QString::fromStdString(ch).toHtmlEscaped();
    }
    t += "<pre>" + QString::fromStdString(T::format_grid_summary(c)).toHtmlEscaped() + "</pre>";
    mesh_info_->setText(t);
    if (!ok)
        mesh_error_->setText(touching ? "a station next to a touching one does not cut one suction and one pressure surface"
                                      : "the first or last blade station does not cut one suction and one pressure surface");
    status_->setText(QString("mesh %1 x %2").arg(gr.n_m()).arg(gr.n_eta()));
}

// ── Solver ───────────────────────────────────────────────────────────────────

QWidget* TurbolenzaWindow::solverPage()
{
    const T::CaseSettings d;
    auto* inner = new QWidget;
    auto* v = new QVBoxLayout(inner);
    v->addWidget(help("Every solver input of the case (v1 scripts/run_full_solver.py; the defaults are its current values). "
                      "The coupled solve runs at most min(max density, max Kutta) passes.", inner));
    auto* rc = new QGroupBox("Run control", inner);
    auto* rf = new QFormLayout(rc);
    case_name_ = new QLineEdit(QString::fromStdString(d.case_name), rc);
    mode_ = new QComboBox(rc);
    mode_->addItems({"coupled_kutta (density + Kutta)", "fixed_exit (density only, fixed discharge angle)"});
    auto* fx = new QHBoxLayout;
    fixed_is_kappa_ = new QCheckBox("the blade TE angle κ_TE", rc);
    fixed_is_kappa_->setChecked(!d.fixed_exit_angle_deg.has_value());
    fixed_angle_ = dspin(rc, -85.0, 85.0, 4, 0.5, "deg");
    fixed_angle_->setValue(d.fixed_exit_angle_deg.value_or(20.0));
    fx->addWidget(fixed_is_kappa_);
    fx->addWidget(fixed_angle_);
    rf->addRow("case name", case_name_);
    rf->addRow("solver mode", mode_);
    rf->addRow("fixed exit angle", fx);
    v->addWidget(rc);
    auto* dg = new QGroupBox("Density iteration", inner);
    auto* df = new QFormLayout(dg);
    tol_rho_ = sci(dg, d.density_tolerance);
    auto* vw = new QHBoxLayout;
    vel_is_rho_ = new QCheckBox("= density tolerance", dg);
    vel_is_rho_->setChecked(!d.velocity_tolerance.has_value());
    tol_w_ = sci(dg, d.velocity_tolerance.value_or(d.density_tolerance));
    vw->addWidget(vel_is_rho_);
    vw->addWidget(tol_w_);
    max_rho_ = new QSpinBox(dg);
    max_rho_->setRange(1, 10000000);
    max_rho_->setValue(d.max_density_iterations);
    lambda_rho_ = dspin(dg, 0.001, 1.0, 4, 0.05);
    lambda_rho_->setValue(d.density_relaxation);
    stop_sonic_ = new QCheckBox("stop at the first pass with M_rel >= 1 (TransonicFlowError)", dg);
    stop_sonic_->setChecked(d.stop_at_sonic);
    df->addRow("density tolerance", tol_rho_);
    df->addRow("velocity tolerance", vw);
    df->addRow("max density passes", max_rho_);
    df->addRow("relaxation λ_ρ", lambda_rho_);
    df->addRow(stop_sonic_);
    v->addWidget(dg);
    auto* kg = new QGroupBox("Kutta condition", inner);
    auto* kf = new QFormLayout(kg);
    tol_k_ = sci(kg, d.kutta_tolerance);
    max_k_ = new QSpinBox(kg);
    max_k_->setRange(1, 10000000);
    max_k_->setValue(d.max_kutta_iterations);
    lambda_k_ = dspin(kg, 0.001, 1.0, 4, 0.05);
    lambda_k_->setValue(d.kutta_relaxation);
    kutta_form_ = new QComboBox(kg);
    kutta_form_->addItem("Wall speeds W0 = W1 (Aungier 2003 Eq. 5-34)");
    kutta_form_->addItem("Averaged TE speeds (Aungier 2000 Eq. 13-58)");
    kutta_form_->addItem("Gostelow fairing (rounded TE, ARC CP 872 Sec. 5)");
    kutta_form_->setCurrentIndex(d.te_condition == T::TeCondition::GostelowFairing ? 2
                                 : d.kutta_form == T::KuttaForm::Averaged       ? 1
                                                                                : 0);
    kutta_form_->setToolTip("Wall speeds: the residual is W_SS - W_PS at the last blade station (the default).\n"
                            "Averaged: W~ = W/2 + W_m / (cos beta0 + cos beta1) on each wall, the average of the flow "
                            "inside and outside the row (Aungier 2000 Eq. 13-58), in the residual and in the "
                            "exit-angle correction; recommended for large beta0 - beta1 at the trailing edge.\n"
                            "Gostelow fairing: the coupled Kutta solve (wall speeds) first, then fixed-exit solves and a "
                            "bracketed Brent search for equal faired static pressures in the TE plane (the surface Cp "
                            "extrapolated straight from x0 with the tangent at x0). Inviscid, coupled mode only.");
    gostelow_x0_ = dspin(kg, 0.5, 0.99, 3, 0.01);
    gostelow_x0_->setValue(d.gostelow.fairing.x0);
    gostelow_x0_->setToolTip("Fairing start x0 of the geometric LE-to-TE-point chord (Gostelow: 0.85)");
    gostelow_method_ = new QComboBox(kg);
    gostelow_method_->addItem("tangent: LS quadratic over [x0 - h, x0 + h] (default)");
    gostelow_method_->addItem("LS line over [x0, 0.95] (sensitivity only, not Gostelow's tangent)");
    gostelow_method_->setCurrentIndex(d.gostelow.fairing.method == T::TangentMethod::ForwardLine ? 1 : 0);
    gostelow_h_ = dspin(kg, 0.005, 0.2, 3, 0.005);
    gostelow_h_->setValue(d.gostelow.fairing.half_width);
    gostelow_h_->setToolTip("Half width h of the quadratic fit window (default 0.03); at least 4 wall nodes are needed");
    auto gostelow_enable = [this] {
        const bool on = kutta_form_->currentIndex() == 2;
        gostelow_x0_->setEnabled(on);
        gostelow_method_->setEnabled(on);
        gostelow_h_->setEnabled(on && gostelow_method_->currentIndex() == 0);
    };
    connect(kutta_form_, &QComboBox::currentIndexChanged, this, gostelow_enable);
    connect(gostelow_method_, &QComboBox::currentIndexChanged, this, gostelow_enable);
    gostelow_enable();
    auto* es = new QHBoxLayout;
    exit_start_ = new QComboBox(kg);
    exit_start_->addItems({"blade_te_angle", "manual"});
    exit_start_->setCurrentIndex(d.initial_exit_angle_mode == T::ExitAngleStart::Manual ? 1 : 0);
    exit_start_deg_ = dspin(kg, -85.0, 85.0, 4, 0.5, "deg");
    exit_start_deg_->setValue(d.initial_exit_angle_deg.value_or(20.0));
    es->addWidget(exit_start_);
    es->addWidget(exit_start_deg_);
    kf->addRow("TE condition", kutta_form_);
    kf->addRow("Gostelow x0", gostelow_x0_);
    kf->addRow("Gostelow tangent", gostelow_method_);
    kf->addRow("Gostelow half width h", gostelow_h_);
    kf->addRow("Kutta tolerance ε_K", tol_k_);
    kf->addRow("max Kutta corrections", max_k_);
    kf->addRow("relaxation λ_K", lambda_k_);
    kf->addRow("initial exit angle", es);
    v->addWidget(kg);
    auto* cg = new QGroupBox("Compute", inner);
    auto* cf = new QFormLayout(cg);
    threads_ = new QSpinBox(cg);
    threads_->setRange(1, std::max(1, T::max_threads()));
    threads_->setValue(std::clamp(d.threads, 1, threads_->maximum()));
    threads_->setToolTip(QString("1 .. %1 (the machine's threads, at most %2)").arg(T::max_threads()).arg(T::kMaxThreads));
    linear_ = new QComboBox(cg);
    linear_->addItems({"Eigen SparseLU", "MKL PARDISO"});
    if (auto* m = qobject_cast<QStandardItemModel*>(linear_->model())) m->item(1)->setEnabled(T::pardiso_available());
    linear_->setItemData(1, T::pardiso_available() ? "parallel sparse direct solver (agrees with SparseLU to round-off)"
                                                    : "not in this build (Intel MKL not found)",
                         Qt::ToolTipRole);
    measure_ = new QCheckBox("measure the run time (wall, CPU, effective cores)", cg);
    measure_->setChecked(d.measure_runtime);
    cf->addRow("cores", threads_);
    cf->addRow("linear solver", linear_);
    cf->addRow(measure_);
    v->addWidget(cg);
    bl_box_ = new QGroupBox("Boundary layer (Aungier Sec. 5.6)", inner);
    auto* bf = new QFormLayout(bl_box_);
    viscous_ = new QCheckBox("compute the blade-surface boundary layer (not in v1)", bl_box_);
    viscous_->setChecked(d.viscous);
    bl_coupling_ = new QComboBox(bl_box_);
    bl_coupling_->addItems({"one_way (Aungier's analysis: the layer from the inviscid flow)",
                            "two_way (transpiration: the equivalent inviscid flow)"});
    bl_coupling_->setCurrentIndex(d.bl_coupling == T::BlCoupling::TwoWay ? 1 : 0);
    bl_cf_ = new QComboBox(bl_box_);
    bl_cf_->addItems({"centrifugal_2000: ½ c_f = μ/(ρWδ') (2 + Λ/6), Eq. 15-20",
                      "axial_2003_as_printed: ½ c_f = μ/(ρWδ') (1 + Λ/6), Eq. 5-123"});
    bl_cf_->setCurrentIndex(d.laminar_cf_form == T::LaminarCfForm::Axial2003AsPrinted ? 1 : 0);
    bl_wake_ = new QComboBox(bl_box_);
    bl_wake_->addItems({"constant (m_wake = m_SS + m_PS at the TE)", "marched (Head / Green with τ_w = 0)"});
    bl_wake_->setCurrentIndex(d.wake_model == T::WakeModel::Marched ? 1 : 0);
    bl_omega_ = dspin(bl_box_, 0.001, 1.0, 4, 0.05);
    bl_omega_->setValue(d.bl_relaxation);
    bl_tol_ = sci(bl_box_, d.bl_tolerance);
    bl_max_ = new QSpinBox(bl_box_);
    bl_max_->setRange(0, 100000);
    bl_max_->setValue(d.max_bl_iterations);
    bl_re_tr_ = dspin(bl_box_, 1.0, 1e6, 2, 10.0);
    bl_re_tr_->setValue(d.transition_re_theta);
    bl_hk_ = dspin(bl_box_, 1.01, 10.0, 3, 0.05);
    bl_hk_->setValue(d.separation_hk);
    bf->addRow(viscous_);
    bf->addRow("coupling", bl_coupling_);
    bf->addRow("laminar c_f form", bl_cf_);
    bf->addRow("wake model", bl_wake_);
    bf->addRow("relaxation ω_BL", bl_omega_);
    bf->addRow("tolerance (max change of m)", bl_tol_);
    bf->addRow("max BL iterations", bl_max_);
    bf->addRow("transition Re_θ (Eq. 5-126)", bl_re_tr_);
    bf->addRow("separation H_k (p. 111)", bl_hk_);
    v->addWidget(bl_box_);
    auto* br = new QHBoxLayout;
    run_ = new QPushButton("Run", inner);
    stop_ = new QPushButton("Stop", inner);
    stop_->setEnabled(false);
    br->addWidget(run_);
    br->addWidget(stop_);
    br->addStretch(1);
    v->addLayout(br);
    v->addStretch(1);
    connect(run_, &QPushButton::clicked, this, [this] { startRun(); });
    connect(stop_, &QPushButton::clicked, this, [this] { stopRun(); });
    connect(mode_, &QComboBox::currentIndexChanged, this, [this] { updateSolverEnabled(); });
    connect(fixed_is_kappa_, &QCheckBox::toggled, this, [this] { updateSolverEnabled(); });
    connect(vel_is_rho_, &QCheckBox::toggled, this, [this] { updateSolverEnabled(); });
    connect(exit_start_, &QComboBox::currentIndexChanged, this, [this] { updateSolverEnabled(); });
    connect(viscous_, &QCheckBox::toggled, this, [this] { updateSolverEnabled(); });
    connect(bl_coupling_, &QComboBox::currentIndexChanged, this, [this] { updateSolverEnabled(); });
    updateSolverEnabled();
    return scrolled(inner);
}

void TurbolenzaWindow::updateSolverEnabled()
{
    const bool fixed = mode_->currentIndex() == 1;
    fixed_is_kappa_->setEnabled(fixed);
    fixed_angle_->setEnabled(fixed && !fixed_is_kappa_->isChecked());
    tol_w_->setEnabled(!vel_is_rho_->isChecked());
    exit_start_deg_->setEnabled(exit_start_->currentIndex() == 1);
    const bool bl = viscous_->isChecked(), two = bl && bl_coupling_->currentIndex() == 1;
    for (QWidget* w : std::initializer_list<QWidget*>{bl_coupling_, bl_cf_, bl_re_tr_, bl_hk_}) w->setEnabled(bl);
    for (QWidget* w : std::initializer_list<QWidget*>{bl_wake_, bl_omega_, bl_tol_, bl_max_}) w->setEnabled(two);
}

T::CaseSettings TurbolenzaWindow::settings() const
{
    T::CaseSettings s;
    s.case_name = case_name_->text().toStdString();
    s.solver_mode = mode_->currentIndex() == 1 ? T::SolverMode::FixedExit : T::SolverMode::CoupledKutta;
    if (!fixed_is_kappa_->isChecked()) s.fixed_exit_angle_deg = fixed_angle_->value();
    s.gamma = gamma_->value();
    s.gas_constant = gas_r_->value();
    s.inlet_total_pressure = pt_->value();
    s.inlet_total_temperature = tt_->value();
    s.omega = 0.0;  // derived by build_case for a rotating row
    s.stream_surface = layerMode() ? T::StreamSurfaceKind::Layer : T::StreamSurfaceKind::Planar;
    s.row = rotatingRow() ? T::RowMotion::Rotating : T::RowMotion::Stationary;
    s.rpm = rpm_->value();
    s.inlet_absolute_flow_angle_deg = alpha1_->value();
    s.inlet_absolute_mach = mach_abs_->value();
    // planar cascade: the solver's chord and solidity from the nominal fields (BladeGenSource.hpp NominalChord: the
    // factor te_point_x, 1 for every section but herrig_round_te 0.15 %, applied here and only here; the nominal-chord
    // assumption is stated there).  The stream-surface mode replaces both by the placed blade's (build_case)
    const auto nc = nominalChord();
    s.chord = nc.chord();
    s.solidity = nc.solidity();
    s.stagger_deg = stagger_->value();
    s.inlet_mach = mach_given_->isChecked() ? std::optional<double>(mach1_->value()) : std::nullopt;
    s.inlet_flow_angle_deg = beta1_->value();
    s.mass_flow_per_depth_override = mdot_given_->isChecked() ? std::optional<double>(mdot_->value()) : std::nullopt;
    if (level_->currentIndex() < static_cast<int>(T::kGridLevels.size())) {
        s.grid_level = level_->currentText().toStdString();
    } else {
        s.grid_level.reset();
        s.n_passage = n_passage_->value();
        s.n_eta = n_eta_->value();
    }
    s.edge_nodes = edge_nodes_->currentIndex() == 1 ? T::EdgeNodes::Touching : T::EdgeNodes::Inside;
    // not in v1: the grid family and the H-grid's knobs
    s.grid_family = family_->currentIndex() == 2 ? T::GridFamily::EnigmaHGrid : T::GridFamily::Aungier;
    s.hgrid.layout = hg_layout_->currentIndex() == 1 ? T::HGridLayout::Touching : T::HGridLayout::Inside;
    s.hgrid.upstream_nodes = hg_up_->value();
    s.hgrid.blade_nodes = hg_blade_->value();
    s.hgrid.downstream_nodes = hg_down_->value();
    s.hgrid.across_nodes = hg_across_->value();
    s.hgrid.aft_nodes = hg_aft_->value();
    s.hgrid.le_cell = hg_le_->value();
    s.hgrid.te_cell = hg_te_->value();
    s.hgrid.wall_cell = hg_wall_->value();
    s.hgrid.first_x = hg_fx_->value();
    s.hgrid.first_cell = hg_fcell_->value();
    s.hgrid.first_transition = hg_ftr_->value();
    s.hgrid.last_transition = hg_ltr_->value();
    s.hgrid.kutta_x = hg_kx_->value();
    s.hgrid.kutta_cell = hg_kcell_->value();
    s.hgrid.level = hg_level_->value();
    s.hgrid.refinement_ratio = hg_ratio_->value();
    s.upstream_extension_chords = ext_up_->value();
    s.downstream_extension_chords = ext_down_->value();
    s.density_tolerance = sciValue(tol_rho_);
    if (!vel_is_rho_->isChecked()) s.velocity_tolerance = sciValue(tol_w_);
    s.max_density_iterations = max_rho_->value();
    s.density_relaxation = lambda_rho_->value();
    s.stop_at_sonic = stop_sonic_->isChecked();
    s.kutta_tolerance = sciValue(tol_k_);
    s.max_kutta_iterations = max_k_->value();
    s.kutta_relaxation = lambda_k_->value();
    s.kutta_form = kutta_form_->currentIndex() == 1 ? T::KuttaForm::Averaged : T::KuttaForm::WallSpeeds;
    s.te_condition = kutta_form_->currentIndex() == 2 ? T::TeCondition::GostelowFairing : T::TeCondition::Kutta;
    s.gostelow.fairing.x0 = gostelow_x0_->value();
    s.gostelow.fairing.method =
        gostelow_method_->currentIndex() == 1 ? T::TangentMethod::ForwardLine : T::TangentMethod::LocalQuadratic;
    s.gostelow.fairing.half_width = gostelow_h_->value();
    s.initial_exit_angle_mode = exit_start_->currentIndex() == 1 ? T::ExitAngleStart::Manual : T::ExitAngleStart::BladeTeAngle;
    if (exit_start_->currentIndex() == 1) s.initial_exit_angle_deg = exit_start_deg_->value();
    s.threads = threads_->value();
    s.linear_solver = linear_->currentIndex() == 1 ? T::LinearSolverKind::Pardiso : T::LinearSolverKind::SparseLU;
    s.measure_runtime = measure_->isChecked();
    s.viscous = viscous_->isChecked();
    s.bl_coupling = bl_coupling_->currentIndex() == 1 ? T::BlCoupling::TwoWay : T::BlCoupling::OneWay;
    s.laminar_cf_form = bl_cf_->currentIndex() == 1 ? T::LaminarCfForm::Axial2003AsPrinted : T::LaminarCfForm::Centrifugal2000;
    s.wake_model = bl_wake_->currentIndex() == 1 ? T::WakeModel::Marched : T::WakeModel::Constant;
    s.bl_relaxation = bl_omega_->value();
    s.bl_tolerance = sciValue(bl_tol_);
    s.max_bl_iterations = bl_max_->value();
    s.transition_re_theta = bl_re_tr_->value();
    s.separation_hk = bl_hk_->value();
    return s;
}

namespace {

/// The shortest text that reads back as v (a tolerance field: the value of a saved run, exactly).
QString exactText(double v)
{
    if (std::isnan(v)) return "nan";
    for (int p = 1; p <= 17; ++p) {
        const QString t = QString::number(v, 'g', p);
        bool ok = false;
        if (t.toDouble(&ok) == v && ok) return t;
    }
    return QString::number(v, 'g', 17);
}

}  // namespace

void TurbolenzaWindow::applySettings(const T::CaseSettings& s, const std::vector<std::string>* only)
{
    auto want = [only](const char* key) { return !only || std::find(only->begin(), only->end(), key) != only->end(); };
    syncing_ = true;  // no preview per control; the caller rebuilds once
    if (want("case_name")) case_name_->setText(QString::fromStdString(s.case_name));
    if (want("solver_mode")) mode_->setCurrentIndex(s.solver_mode == T::SolverMode::FixedExit ? 1 : 0);
    if (want("fixed_exit_angle_deg")) {
        fixed_is_kappa_->setChecked(!s.fixed_exit_angle_deg);
        if (s.fixed_exit_angle_deg) fixed_angle_->setValue(*s.fixed_exit_angle_deg);
    }
    if (want("gamma")) gamma_->setValue(s.gamma);
    if (want("gas_constant")) gas_r_->setValue(s.gas_constant);
    if (want("inlet_total_pressure")) pt_->setValue(s.inlet_total_pressure);
    if (want("inlet_total_temperature")) tt_->setValue(s.inlet_total_temperature);
    if (want("stream_surface")) surface_->setCurrentIndex(s.stream_surface == T::StreamSurfaceKind::Layer ? 1 : 0);
    if (want("row")) row_->setCurrentIndex(s.row == T::RowMotion::Rotating ? 1 : 0);
    if (want("rpm")) rpm_->setValue(s.rpm);
    if (want("inlet_absolute_flow_angle_deg")) alpha1_->setValue(s.inlet_absolute_flow_angle_deg);
    if (want("inlet_absolute_mach")) mach_abs_->setValue(s.inlet_absolute_mach);
    if (want("stagger_deg")) stagger_->setValue(s.stagger_deg);
    if (want("inlet_mach")) {
        mach_given_->setChecked(s.inlet_mach.has_value());
        if (s.inlet_mach) mach1_->setValue(*s.inlet_mach);
    }
    if (want("inlet_flow_angle_deg")) beta1_->setValue(s.inlet_flow_angle_deg);
    if (want("mass_flow_per_depth_override")) {
        mdot_given_->setChecked(s.mass_flow_per_depth_override.has_value());
        if (s.mass_flow_per_depth_override) mdot_->setValue(*s.mass_flow_per_depth_override);
    }
    // the grid family first (its slot sets the level box), then the level box (its slot keeps the family)
    if (want("grid_family") && want("grid_level"))
        family_->setCurrentIndex(s.grid_family == T::GridFamily::EnigmaHGrid ? 2 : s.grid_level ? 0 : 1);
    else if (want("grid_family") && s.grid_family == T::GridFamily::EnigmaHGrid)
        family_->setCurrentIndex(2);
    if (want("grid_level")) {
        if (s.grid_level) level_->setCurrentText(QString::fromStdString(*s.grid_level));
        else level_->setCurrentIndex(static_cast<int>(T::kGridLevels.size()));
    }
    if (want("n_passage") && s.n_passage) n_passage_->setValue(*s.n_passage);
    if (want("n_eta") && s.n_eta) n_eta_->setValue(*s.n_eta);
    if (want("edge_nodes")) edge_nodes_->setCurrentIndex(s.edge_nodes == T::EdgeNodes::Touching ? 1 : 0);
    {  // the H-grid: every knob (case.json), or the ones the older summary holds (the others keep the page's)
        T::HGridSettings h;  // the page's knobs as settings() reads them
        h.layout = hg_layout_->currentIndex() == 1 ? T::HGridLayout::Touching : T::HGridLayout::Inside;
        h.upstream_nodes = hg_up_->value();
        h.blade_nodes = hg_blade_->value();
        h.downstream_nodes = hg_down_->value();
        h.across_nodes = hg_across_->value();
        h.aft_nodes = hg_aft_->value();
        h.le_cell = hg_le_->value();
        h.te_cell = hg_te_->value();
        h.wall_cell = hg_wall_->value();
        h.first_x = hg_fx_->value();
        h.first_cell = hg_fcell_->value();
        h.first_transition = hg_ftr_->value();
        h.last_transition = hg_ltr_->value();
        h.kutta_x = hg_kx_->value();
        h.kutta_cell = hg_kcell_->value();
        h.level = hg_level_->value();
        h.refinement_ratio = hg_ratio_->value();
        const T::HGridSettings& g = s.hgrid;
        auto take = [&](const char* key, auto& to, const auto& from) {
            if (!only || want(key)) to = from;
        };
        take("hgrid.layout", h.layout, g.layout);
        take("hgrid.upstream_nodes", h.upstream_nodes, g.upstream_nodes);
        take("hgrid.blade_nodes", h.blade_nodes, g.blade_nodes);
        take("hgrid.downstream_nodes", h.downstream_nodes, g.downstream_nodes);
        take("hgrid.across_nodes", h.across_nodes, g.across_nodes);
        take("hgrid.aft_nodes", h.aft_nodes, g.aft_nodes);
        take("hgrid.le_cell", h.le_cell, g.le_cell);
        take("hgrid.te_cell", h.te_cell, g.te_cell);
        take("hgrid.wall_cell", h.wall_cell, g.wall_cell);
        take("hgrid.first_x", h.first_x, g.first_x);
        take("hgrid.first_cell", h.first_cell, g.first_cell);
        take("hgrid.first_transition", h.first_transition, g.first_transition);
        take("hgrid.last_transition", h.last_transition, g.last_transition);
        take("hgrid.kutta_x", h.kutta_x, g.kutta_x);
        take("hgrid.kutta_cell", h.kutta_cell, g.kutta_cell);
        take("hgrid.level", h.level, g.level);
        take("hgrid.refinement_ratio", h.refinement_ratio, g.refinement_ratio);
        setHGridControls(h);  // (the page has no control for samples: settings() gives the default)
    }
    if (want("upstream_extension_chords")) ext_up_->setValue(s.upstream_extension_chords);
    if (want("downstream_extension_chords")) ext_down_->setValue(s.downstream_extension_chords);
    if (want("density_tolerance")) tol_rho_->setText(exactText(s.density_tolerance));
    if (want("velocity_tolerance")) {
        vel_is_rho_->setChecked(!s.velocity_tolerance);
        if (s.velocity_tolerance) tol_w_->setText(exactText(*s.velocity_tolerance));
    }
    if (want("max_density_iterations")) max_rho_->setValue(s.max_density_iterations);
    if (want("density_relaxation")) lambda_rho_->setValue(s.density_relaxation);
    if (want("stop_at_sonic")) stop_sonic_->setChecked(s.stop_at_sonic);
    if (want("kutta_tolerance")) tol_k_->setText(exactText(s.kutta_tolerance));
    if (want("max_kutta_iterations")) max_k_->setValue(s.max_kutta_iterations);
    if (want("kutta_relaxation")) lambda_k_->setValue(s.kutta_relaxation);
    if (want("te_condition") && s.te_condition == T::TeCondition::GostelowFairing) kutta_form_->setCurrentIndex(2);
    else if (want("kutta_form")) kutta_form_->setCurrentIndex(s.kutta_form == T::KuttaForm::Averaged ? 1 : 0);
    else if (want("te_condition") && kutta_form_->currentIndex() == 2) kutta_form_->setCurrentIndex(0);
    if (want("gostelow")) {
        gostelow_x0_->setValue(s.gostelow.fairing.x0);
        gostelow_method_->setCurrentIndex(s.gostelow.fairing.method == T::TangentMethod::ForwardLine ? 1 : 0);
        gostelow_h_->setValue(s.gostelow.fairing.half_width);
    }
    if (want("initial_exit_angle_mode")) exit_start_->setCurrentIndex(s.initial_exit_angle_mode == T::ExitAngleStart::Manual ? 1 : 0);
    if (want("initial_exit_angle_deg") && s.initial_exit_angle_deg) exit_start_deg_->setValue(*s.initial_exit_angle_deg);
    if (want("threads")) threads_->setValue(s.threads);
    if (want("linear_solver")) linear_->setCurrentIndex(s.linear_solver == T::LinearSolverKind::Pardiso ? 1 : 0);
    if (want("measure_runtime")) measure_->setChecked(s.measure_runtime);
    if (want("viscous")) viscous_->setChecked(s.viscous);
    if (want("bl_coupling")) bl_coupling_->setCurrentIndex(s.bl_coupling == T::BlCoupling::TwoWay ? 1 : 0);
    if (want("laminar_cf_form")) bl_cf_->setCurrentIndex(s.laminar_cf_form == T::LaminarCfForm::Axial2003AsPrinted ? 1 : 0);
    if (want("wake_model")) bl_wake_->setCurrentIndex(s.wake_model == T::WakeModel::Marched ? 1 : 0);
    if (want("bl_relaxation")) bl_omega_->setValue(s.bl_relaxation);
    if (want("bl_tolerance")) bl_tol_->setText(exactText(s.bl_tolerance));
    if (want("max_bl_iterations")) bl_max_->setValue(s.max_bl_iterations);
    if (want("transition_re_theta")) bl_re_tr_->setValue(s.transition_re_theta);
    if (want("separation_hk")) bl_hk_->setValue(s.separation_hk);
    syncing_ = false;
    updateSolverEnabled();
    updateRowEnabled();
    mach1_->setEnabled(!rotatingRow() && mach_given_->isChecked());
    mdot_->setEnabled(mdot_given_->isChecked());
    cascade_.reset();
    stream_.reset();
    stream_error_.clear();
    mesh_case_.reset();
}

T::RunCaseRecord TurbolenzaWindow::runRecord(const T::CaseSettings& st, const CaseInput& in) const
{
    T::RunCaseRecord r;
    r.settings = st;
    r.section = in.stream ? in.stream->section : in.section;
    if (in.stream) r.stream = T::stream_blade_record(*in.stream);
    try {  // the Cascade page's nominal values (the solver's chord and solidity are derived from them)
        const T::NominalChord nc = nominalChord();
        r.chord_nominal = nc.chord_nominal;
        r.solidity_nominal = nc.solidity_nominal;
        r.chord_factor = nc.factor;
    } catch (const std::exception&) {
    }
    T::BladeRecord b;
    b.layer = layer_;
    b.source_layer = source_layer_;
    if (source_layer_ >= 0 && source_layer_ < static_cast<int>(s_.design.layers.size()))
        b.source_layer_name = s_.design.layers[static_cast<std::size_t>(source_layer_)].name;
    b.design = in.stream ? Design::to_json(s_.design) : nlohmann::json(nullptr);
    r.blade = T::blade_record_json(b);
    return r;
}

// ── Run and post-processing pages ────────────────────────────────────────────

QWidget* TurbolenzaWindow::runPage()
{
    auto* w = new QWidget;
    auto* v = new QVBoxLayout(w);
    auto* top = new QHBoxLayout;
    run_status_ = new QLabel("no run yet", w);
    run2_ = new QPushButton("Run", w);
    stop2_ = new QPushButton("Stop", w);
    stop2_->setEnabled(false);
    top->addWidget(run_status_, 1);
    top->addWidget(run2_);
    top->addWidget(stop2_);
    v->addLayout(top);
    connect(run2_, &QPushButton::clicked, this, [this] { startRun(); });
    connect(stop2_, &QPushButton::clicked, this, [this] { stopRun(); });
    auto* split = new QSplitter(Qt::Vertical, w);
    log_ = new QPlainTextEdit(split);
    log_->setReadOnly(true);
    log_->setLineWrapMode(QPlainTextEdit::NoWrap);
    QFont mono("Consolas");
    mono.setStyleHint(QFont::Monospace);
    log_->setFont(mono);
    split->addWidget(log_);
    auto* plotHost = new QWidget(split);
    run_plot_box_ = new QVBoxLayout(plotHost);
    run_plot_box_->setContentsMargins(0, 0, 0, 0);
    residuals_ = new PlotWidget(plotHost);
    run_plot_note_ = new QLabel("The residual history is shown in the Residuals window.", plotHost);
    run_plot_note_->hide();
    run_plot_box_->addWidget(run_plot_note_);
    run_plot_box_->addWidget(residuals_);
    split->addWidget(plotHost);
    split->setStretchFactor(0, 2);
    split->setStretchFactor(1, 3);
    v->addWidget(split, 1);
    Tl::drawResiduals(residuals_, {}, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(),
                  std::numeric_limits<double>::quiet_NaN(), "no run yet");
    return w;
}

QWidget* TurbolenzaWindow::postPage()
{
    auto* w = new QWidget;
    auto* v = new QVBoxLayout(w);
    auto* row = new QHBoxLayout;
    auto* bres = new QPushButton("Residuals", w);
    auto* bcon = new QPushButton("Contours", w);
    auto* bload = new QPushButton("Blade loading", w);
    auto* bbl = new QPushButton("Boundary layer", w);
    auto* bsave = new QPushButton("Save results...", w);
    auto* bopen = new QPushButton("Load run...", w);  // not in v1: a saved run folder (case.json + solution.json)
    bopen->setToolTip("Load a saved run folder: its inputs on every page and its solution in the plots (no solve); Run "
                      "solves the same case again. An older folder (run_summary.json only) restores its inputs and "
                      "residual history.");
    for (auto* b : {bres, bcon, bload, bbl, bsave, bopen}) row->addWidget(b);
    row->addStretch(1);
    v->addLayout(row);
    connect(bres, &QPushButton::clicked, this, [this] { showResiduals(); });
    connect(bcon, &QPushButton::clicked, this, [this] { showContours(); });
    connect(bload, &QPushButton::clicked, this, [this] { showLoading(); });
    connect(bbl, &QPushButton::clicked, this, [this] { showBoundaryLayer(); });
    connect(bsave, &QPushButton::clicked, this, [this] { saveDialog(); });
    connect(bopen, &QPushButton::clicked, this, [this] { loadDialog(); });
    report_ = new QLabel("no run yet", w);
    QFont mono("Consolas");
    mono.setStyleHint(QFont::Monospace);
    report_->setFont(mono);
    report_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    report_->setAlignment(Qt::AlignTop | Qt::AlignLeft);
    v->addWidget(scrolled(report_), 1);
    return w;
}

// ── Mesh independence ────────────────────────────────────────────────────────

QWidget* TurbolenzaWindow::studyPage()
{
    auto* w = new QWidget;
    auto* v = new QVBoxLayout(w);
    v->addWidget(help("Mesh independence: the same case solved on each checked standard grid level, one after the other, "
                      "the coarsest first. Every other input is taken from the Blade, Cascade, Mesh (extensions and the "
                      "first / last blade node layout) and Solver pages; the Mesh page's grid level and explicit "
                      "n_passage x n_eta are not used. A level that fails is recorded and the study goes on.", w));
    auto* lg = new QGroupBox("Grid levels", w);
    auto* lh = new QHBoxLayout(lg);
    // not in v1: the study's grid family
    study_family_ = new QComboBox(lg);
    study_family_->addItem("Aungier standard levels");
    study_family_->addItem("ENIGMAgrid H-grid levels (general solver)");
    study_family_->setToolTip("ENIGMAgrid H-grid: the Mesh page's H-grid knobs at levels L0 .. L<n-1> (every count of "
                              "cells times r^k, every cell / r^k, x_F and x_K fixed); the dm/c column is then the Kutta "
                              "column's m' step / c");
    lh->addWidget(study_family_);
    for (const char* name : T::kGridLevels) {
        auto* c = new QCheckBox(name, lg);
        c->setChecked(true);
        lh->addWidget(c);
        study_check_.push_back(c);
    }
    study_hlevels_ = new QSpinBox(lg);
    study_hlevels_->setRange(1, 8);
    study_hlevels_->setValue(4);
    study_hlevels_->setPrefix("H-grid levels: ");
    lh->addWidget(study_hlevels_);
    lh->addStretch(1);
    auto studyFamily = [this] {
        const bool hgrid = study_family_->currentIndex() == 1;
        for (auto* c : study_check_) c->setEnabled(!hgrid);
        study_hlevels_->setEnabled(hgrid);
    };
    connect(study_family_, &QComboBox::currentIndexChanged, this, studyFamily);
    studyFamily();
    v->addWidget(lg);
    auto* br = new QHBoxLayout;
    study_run_ = new QPushButton("Run mesh study", w);
    study_stop_ = new QPushButton("Stop", w);
    study_stop_->setEnabled(false);
    study_save_ = new QPushButton("Save mesh study...", w);
    study_save_->setEnabled(false);
    study_status_ = new QLabel("no mesh study yet", w);
    br->addWidget(study_run_);
    br->addWidget(study_stop_);
    br->addWidget(study_save_);
    br->addWidget(study_status_, 1);
    v->addLayout(br);
    connect(study_run_, &QPushButton::clicked, this, [this] { startStudy(); });
    connect(study_stop_, &QPushButton::clicked, this, [this] { stopStudy(); });
    connect(study_save_, &QPushButton::clicked, this, [this] { saveStudyDialog(); });
    auto* split = new QSplitter(Qt::Vertical, w);
    study_table_ = new QTableWidget(0, 8, split);
    study_table_->setHorizontalHeaderLabels({"level", "n_m x n_eta", "dm/c (H-grid: Kutta cell/c)", "passes", "status", "β_out [deg]",
                                             "max Mach", "wall time [s]"});
    study_table_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    study_table_->verticalHeader()->hide();
    study_table_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    study_table_->horizontalHeader()->setSectionResizeMode(4, QHeaderView::Stretch);
    split->addWidget(study_table_);
    study_residuals_ = new PlotWidget(split);
    split->addWidget(study_residuals_);
    split->setStretchFactor(0, 2);
    split->setStretchFactor(1, 3);
    v->addWidget(split, 1);
    Tl::drawResiduals(study_residuals_, {}, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(),
                      std::numeric_limits<double>::quiet_NaN(), "no mesh study yet");
    return w;
}

}  // namespace Designer
