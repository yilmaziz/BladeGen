#include "ParameterPanel.hpp"

#include "profile/PhysicalThickness.hpp"
#include "profile/PsOffsets.hpp"

#include <QApplication>
#include <QElapsedTimer>
#include <QGridLayout>
#include <QSignalBlocker>
#include <QMessageBox>
#include <QTimer>
#include <QToolButton>

#include <QButtonGroup>
#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QPushButton>
#include <QSlider>
#include <QSpinBox>
#include <QStandardItemModel>
#include <QTabWidget>
#include <QToolBox>
#include <QVBoxLayout>

#include <cmath>
#include <map>

namespace Designer {

using namespace BladeGen;

Knob::Knob(const QString& label, double lo, double hi, int decimals, QWidget* parent, const QString& tip)
    : QWidget(parent), lo_(lo), hi_(hi)
{
    auto* l = new QHBoxLayout(this);
    l->setContentsMargins(0, 0, 0, 0);
    auto* lab = new QLabel(label, this);
    lab->setMinimumWidth(118);
    lab->setToolTip(tip.isEmpty() ? label : tip);
    slider_ = new QSlider(Qt::Horizontal, this);
    slider_->setRange(0, 1000);
    slider_->setMinimumWidth(90);
    spin_ = new QDoubleSpinBox(this);
    spin_->setRange(lo, hi);
    spin_->setDecimals(decimals);
    spin_->setSingleStep(std::pow(10.0, -decimals) * 10.0 > (hi - lo) / 50.0 ? (hi - lo) / 100.0 : std::pow(10.0, 1 - decimals));
    spin_->setKeyboardTracking(false);
    spin_->setMinimumWidth(78);
    l->addWidget(lab);
    l->addWidget(slider_, 1);
    l->addWidget(spin_);
    connect(slider_, &QSlider::valueChanged, this, [this](int v) {
        const double x = lo_ + (hi_ - lo_) * v / 1000.0;
        spin_->blockSignals(true);
        spin_->setValue(x);
        spin_->blockSignals(false);
        emit changed(spin_->value());
    });
    connect(spin_, &QDoubleSpinBox::valueChanged, this, [this](double v) {
        slider_->blockSignals(true);
        slider_->setValue(static_cast<int>(std::lround(1000.0 * (v - lo_) / (hi_ - lo_))));
        slider_->blockSignals(false);
        emit changed(v);
    });
}

void Knob::setValue(double v)
{
    spin_->blockSignals(true);
    slider_->blockSignals(true);
    if (v < lo_ || v > hi_) {  // values outside the suggested range widen it rather than being clamped
        lo_ = std::min(lo_, v);
        hi_ = std::max(hi_, v);
        spin_->setRange(lo_, hi_);
    }
    spin_->setValue(v);
    slider_->setValue(static_cast<int>(std::lround(1000.0 * (v - lo_) / (hi_ - lo_))));
    spin_->blockSignals(false);
    slider_->blockSignals(false);
}

double Knob::value() const { return spin_->value(); }

// ─────────────────────────────────────────────────────────────────────────────

namespace {
constexpr int kTeRadii = 3;
constexpr double kTeRadius[kTeRadii] = {0.0015, 0.01, 0.02};  // Naca65Params::validate's herrig_round_te radii
}  // namespace

QComboBox* makeTeRadiusCombo(QWidget* parent)
{
    auto* c = new QComboBox(parent);
    c->addItem("TE_r 0.15 % c (NACA Report 1368 Table I, blower blade)", kTeRadius[0]);
    c->addItem("TE_r 1 % c (RM L51J16 Table V)", kTeRadius[1]);
    c->addItem("TE_r 2 % c (RM L51J16 Table V)", kTeRadius[2]);
    c->setToolTip("herrig_round_te: radius of the circular TE in nominal chords; only the three published radii exist. "
                  "0.15 %: the TE point lies at x = 1.0014876 nominal chords (te_point_x), so BladeGen's chord (LE to TE "
                  "point) is 1.0014876 nominal chords");
    return c;
}

void setTeRadiusCombo(QComboBox* c, double r)
{
    const QSignalBlocker block(c);
    while (c->count() > kTeRadii) c->removeItem(kTeRadii);  // a flagged value of an earlier sync
    for (int i = 0; i < kTeRadii; ++i)
        if (std::abs(r - kTeRadius[i]) <= 1e-12) {  // validate()'s tolerance
            c->setCurrentIndex(i);
            return;
        }
    // not one of the three (a loaded design file): shown as it is and flagged; the layer keeps it and is refused
    c->addItem(QString("TE_r %1 c: not valid (0.0015, 0.01 or 0.02)").arg(r, 0, 'g', 10), r);
    c->setCurrentIndex(kTeRadii);
}

double teRadiusOf(const QComboBox* c, int i) { return c->itemData(i).toDouble(); }

// ─────────────────────────────────────────────────────────────────────────────

namespace {

QDoubleSpinBox* coord(QWidget* parent)
{
    auto* s = new QDoubleSpinBox(parent);
    s->setRange(-1e5, 1e5);
    s->setDecimals(6);
    s->setKeyboardTracking(false);
    s->setMinimumWidth(110);
    return s;
}

}  // namespace

ParameterPanel::ParameterPanel(Session& s, QWidget* parent) : QWidget(parent), s_(s)
{
    auto* l = new QVBoxLayout(this);
    l->setContentsMargins(4, 4, 4, 4);
    auto* box = new QToolBox(this);
    box->addItem(meridionalPage(), "Initial Meridional Configuration");
    box->addItem(layerPage(), "Layers and Profiles");
    box->addItem(bladePage(), "Blade and Mesh");
    box->setCurrentIndex(1);
    l->addWidget(box);
    sync();
}

Design::Layer& ParameterPanel::layer()
{
    return s_.design.layers[static_cast<std::size_t>(std::clamp(s_.active_layer, 0, static_cast<int>(s_.design.layers.size()) - 1))];
}

void ParameterPanel::changed()
{
    if (syncing_) return;
    updateEnabled();
    emit designChanged();
}

QWidget* ParameterPanel::meridionalPage()
{
    auto* w = new QWidget(this);
    auto* v = new QVBoxLayout(w);
    auto* help = new QLabel("Axial compressor: hub and casing points at the LE and TE in cylindrical coordinates "
                            "(Z axial, R radius, mm).  Between LE and TE each wall follows Bell & Mehta's fifth-order "
                            "contour (zero slope and curvature at both ends, cylinders upstream / downstream) or a "
                            "straight line.", w);
    help->setWordWrap(true);
    v->addWidget(help);
    auto wall = [&](const QString& name, Wall& W, Blade::WallPoints Blade::MeridionalConfig::*pts, Blade::WallLaw Blade::MeridionalConfig::*law) {
        auto* g = new QGroupBox(name, w);
        auto* f = new QGridLayout(g);
        W.z_le = coord(g);
        W.r_le = coord(g);
        W.z_te = coord(g);
        W.r_te = coord(g);
        f->addWidget(new QLabel("LE   Z:"), 0, 0);
        f->addWidget(W.z_le, 0, 1);
        f->addWidget(new QLabel("R:"), 0, 2);
        f->addWidget(W.r_le, 0, 3);
        f->addWidget(new QLabel("TE   Z:"), 1, 0);
        f->addWidget(W.z_te, 1, 1);
        f->addWidget(new QLabel("R:"), 1, 2);
        f->addWidget(W.r_te, 1, 3);
        W.bell = new QPushButton("Bell && Mehta", g);
        W.linear = new QPushButton("Linear", g);
        W.bell->setCheckable(true);
        W.linear->setCheckable(true);
        W.bell->setToolTip("R(z) = R_LE + (R_TE - R_LE)(6ξ⁵ - 15ξ⁴ + 10ξ³), ξ = (z - z_LE)/(z_TE - z_LE): G2 onto cylinders");
        W.linear->setToolTip("straight line through the LE and TE points, continued straight");
        auto* grp = new QButtonGroup(g);
        grp->setExclusive(true);
        grp->addButton(W.bell);
        grp->addButton(W.linear);
        f->addWidget(W.bell, 2, 0, 1, 2);
        f->addWidget(W.linear, 2, 2, 1, 2);
        v->addWidget(g);
        for (auto* sb : {W.z_le, W.r_le, W.z_te, W.r_te})
            connect(sb, &QDoubleSpinBox::valueChanged, this, [this, &W, pts] {
                if (syncing_) return;
                auto& p = s_.design.meridional.*pts;
                p = {W.z_le->value(), W.r_le->value(), W.z_te->value(), W.r_te->value()};
                changed();
            });
        connect(W.bell, &QPushButton::toggled, this, [this, law](bool on) {
            if (syncing_ || !on) return;
            s_.design.meridional.*law = Blade::WallLaw::BellMehta;
            changed();
        });
        connect(W.linear, &QPushButton::toggled, this, [this, law](bool on) {
            if (syncing_ || !on) return;
            s_.design.meridional.*law = Blade::WallLaw::Linear;
            changed();
        });
    };
    wall("Casing (shroud)", casing_, &Blade::MeridionalConfig::casing, &Blade::MeridionalConfig::casing_law);
    wall("Hub", hub_, &Blade::MeridionalConfig::hub, &Blade::MeridionalConfig::hub_law);
    auto* g = new QGroupBox("Inlet / outlet extensions (× axial LE–TE length)", w);
    auto* f = new QFormLayout(g);
    ext_in_ = new QDoubleSpinBox(g);
    ext_out_ = new QDoubleSpinBox(g);
    for (auto* e : {ext_in_, ext_out_}) {
        e->setRange(0.05, 5.0);
        e->setSingleStep(0.05);
        e->setDecimals(3);
        e->setKeyboardTracking(false);
    }
    f->addRow("inlet", ext_in_);
    f->addRow("outlet", ext_out_);
    connect(ext_in_, &QDoubleSpinBox::valueChanged, this, [this](double x) { s_.design.meridional.inlet_extension = x; changed(); });
    connect(ext_out_, &QDoubleSpinBox::valueChanged, this, [this](double x) { s_.design.meridional.outlet_extension = x; changed(); });
    v->addWidget(g);
    // stacking of the sections (Vos et al. 2025, Sec. 4)
    auto* sg = new QGroupBox("Stacking of the sections", w);
    auto* sl = new QVBoxLayout(sg);
    auto* sh = new QLabel("Prescribed LE / TE lines: each section's LE and TE sit on the meridional LE / TE lines, so "
                          "the chord follows.  Reference point: each section's centre of gravity (or LE, TE) sits on "
                          "the stacking line, and the chord is free (chord scale on the layer page).  Variant 1: every "
                          "reference point at the same Z and θ, a radial line.  Variant 2: each one at the point of its "
                          "stream surface closest to the previous layer's, along the stream-surface normals.", sg);
    sh->setWordWrap(true);
    sl->addWidget(sh);
    stacking_mode_ = new QComboBox(sg);
    stacking_mode_->addItems({"prescribed LE / TE lines", "reference point · variant 1: same Z and θ (radial line)",
                              "reference point · variant 2: closest point to the previous layer"});
    sl->addWidget(stacking_mode_);
    auto* srow = new QHBoxLayout;
    srow->addWidget(new QLabel("reference point", sg));
    stacking_ref_ = new QComboBox(sg);
    stacking_ref_->addItems({"centre of gravity", "leading edge", "trailing edge"});
    srow->addWidget(stacking_ref_, 1);
    sl->addLayout(srow);
    auto* zrow = new QHBoxLayout;
    stacking_z_ = coord(sg);
    stacking_theta_ = coord(sg);
    stacking_theta_->setRange(-180.0, 180.0);
    stacking_z_->setToolTip("axial position of the first (hub) layer's reference point");
    stacking_theta_->setToolTip("angle of every reference point");
    zrow->addWidget(new QLabel("hub Z_ref [mm]", sg));
    zrow->addWidget(stacking_z_);
    zrow->addWidget(new QLabel("θ_ref [deg]", sg));
    zrow->addWidget(stacking_theta_);
    sl->addLayout(zrow);
    stacking_take_ = new QPushButton("Take Z_ref, θ_ref from the current hub section", sg);
    stacking_take_->setToolTip("the hub section's reference point stays where it is now");
    sl->addWidget(stacking_take_);
    v->addWidget(sg);
    connect(stacking_mode_, &QComboBox::currentIndexChanged, this, [this](int i) {
        if (syncing_ || i < 0) return;
        auto& st = s_.design.stacking;
        // from the LE / TE lines: the hub section stays where it was (read before the mode changes)
        if (st.mode == Design::Stacking::Mode::Edges && i > 0) takeStackingPoint();
        st.mode = i == 0 ? Design::Stacking::Mode::Edges : Design::Stacking::Mode::ReferencePoint;
        if (i > 0) st.variant = i == 1 ? Design::Stacking::Variant::SameZTheta : Design::Stacking::Variant::ClosestPoint;
        changed();
    });
    connect(stacking_ref_, &QComboBox::currentIndexChanged, this, [this](int i) {
        if (syncing_ || i < 0) return;
        s_.design.stacking.reference = static_cast<Design::Stacking::Reference>(i);
        changed();
    });
    connect(stacking_z_, &QDoubleSpinBox::valueChanged, this, [this](double x) {
        if (syncing_) return;
        s_.design.stacking.z_ref = x;
        changed();
    });
    connect(stacking_theta_, &QDoubleSpinBox::valueChanged, this, [this](double x) {
        if (syncing_) return;
        s_.design.stacking.theta_ref_deg = x;
        changed();
    });
    connect(stacking_take_, &QPushButton::clicked, this, [this] {
        takeStackingPoint();
        changed();
    });
    // re-stagger of the whole blade
    auto* rg = new QGroupBox("Re-stagger the whole blade", w);
    auto* rl = new QVBoxLayout(rg);
    auto* rh = new QLabel("Turns every section by the same angle about a radial axis; every metal angle changes by "
                          "that angle.  + closes the blade (more stall margin), − opens it (more flow).  Rotors: "
                          "about the hub LE.", rg);
    rh->setWordWrap(true);
    rl->addWidget(rh);
    restagger_ = new Knob("re-stagger Δγ [deg]", -15, 15, 3, rg, "added to the stagger of every layer; the sections turn about the axis");
    rl->addWidget(restagger_);
    auto* ar = new QHBoxLayout;
    ar->addWidget(new QLabel("axis through", rg));
    restagger_axis_ = new QComboBox(rg);
    restagger_axis_->addItems({"hub section", "mid-span section", "tip section", "point (Z, θ)"});
    restagger_axis_->setToolTip("the radial line the blade turns about passes through this point");
    ar->addWidget(restagger_axis_, 1);
    rl->addLayout(ar);
    restagger_chord_ = new Knob("at chord x/c", 0.0, 1.0, 3, rg, "pivot on the reference section's chord line: 0 = LE, 1 = TE");
    rl->addWidget(restagger_chord_);
    auto* pr = new QHBoxLayout;
    restagger_z_ = coord(rg);
    restagger_theta_ = coord(rg);
    restagger_theta_->setRange(-180.0, 180.0);
    pr->addWidget(new QLabel("Z [mm]", rg));
    pr->addWidget(restagger_z_);
    pr->addWidget(new QLabel("θ [deg]", rg));
    pr->addWidget(restagger_theta_);
    rl->addLayout(pr);
    v->addWidget(rg);
    connect(restagger_, &Knob::changed, this, [this](double x) { s_.design.restagger.angle_deg = x; changed(); });
    connect(restagger_chord_, &Knob::changed, this, [this](double x) { s_.design.restagger.chord_fraction = x; changed(); });
    connect(restagger_axis_, &QComboBox::currentIndexChanged, this, [this](int i) {
        if (syncing_ || i < 0) return;
        s_.design.restagger.axis = static_cast<Design::Restagger::Axis>(i);
        changed();
    });
    connect(restagger_z_, &QDoubleSpinBox::valueChanged, this, [this](double x) {
        if (syncing_) return;
        s_.design.restagger.z = x;
        changed();
    });
    connect(restagger_theta_, &QDoubleSpinBox::valueChanged, this, [this](double x) {
        if (syncing_) return;
        s_.design.restagger.theta_deg = x;
        changed();
    });
    v->addStretch(1);
    return w;
}

QWidget* ParameterPanel::layerPage()
{
    auto* w = new QWidget(this);
    auto* v = new QVBoxLayout(w);
    // layer selector
    auto* row = new QHBoxLayout;
    layers_ = new QButtonGroup(w);
    layers_->setExclusive(true);
    for (int j = 0; j < static_cast<int>(s_.design.layers.size()); ++j) {
        auto* b = new QPushButton(QString::fromStdString(s_.design.layers[static_cast<std::size_t>(j)].name), w);
        b->setCheckable(true);
        layers_->addButton(b, j);
        row->addWidget(b);
    }
    connect(layers_, &QButtonGroup::idClicked, this, [this](int id) {
        s_.active_layer = id;
        sync();
        emit activeLayerChanged();
    });
    v->addLayout(row);
    // method
    auto* mrow = new QHBoxLayout;
    mrow->addWidget(new QLabel("construction:", w));
    method_ = new QComboBox(w);
    method_->addItems({"NACA 65", "Custom", "NACA 65 + Custom", "DCA (planned)", "C4 (planned)"});
    if (auto* model = qobject_cast<QStandardItemModel*>(method_->model()))
        for (int i : {3, 4}) model->item(i)->setEnabled(false);
    mrow->addWidget(method_, 1);
    v->addLayout(mrow);
    connect(method_, &QComboBox::currentIndexChanged, this, [this](int i) {
        if (syncing_ || i > 2) return;
        layer().method = static_cast<Design::Method>(i);
        changed();
    });
    // placement
    auto* pg = new QGroupBox("Placement on the stream surface", w);
    auto* pl = new QVBoxLayout(pg);
    stagger_ = new Knob("stagger γ [deg]", -70, 70, 3, pg, "chord angle from the m' axis toward +θ");
    theta_le_ = new Knob("θ LE [deg] (lean)", -30, 30, 3, pg);
    solidity_ = new Knob("solidity (2-D)", 0.3, 3.0, 3, pg, "2-D cascade solidity for exports; the 3-D solidity follows from the blade count");
    chord_scale_ = new Knob("chord scale (reference-point stacking)", 0.5, 2.0, 3, pg,
                            "c' = scale × the chord of the prescribed LE / TE lines; used when the sections are stacked on a reference point");
    for (auto* k : {stagger_, theta_le_, chord_scale_, solidity_}) pl->addWidget(k);
    connect(chord_scale_, &Knob::changed, this, [this](double x) { layer().chord_scale = x; changed(); });
    connect(stagger_, &Knob::changed, this, [this](double x) { layer().stagger_deg = x; changed(); });
    connect(theta_le_, &Knob::changed, this, [this](double x) { layer().theta_le_deg = x; changed(); });
    connect(solidity_, &Knob::changed, this, [this](double x) { layer().solidity = x; changed(); });
    v->addWidget(pg);
    // NACA 65
    naca_box_ = new QGroupBox("NACA 65-(Cl0 A10) t/c", w);
    auto* nl = new QVBoxLayout(naca_box_);
    cl0_ = new Knob("Cl0 (A10 mean line)", 0.0, 2.5, 3, naca_box_);
    tc_ = new Knob("t_max / c", 0.02, 0.20, 4, naca_box_);
    nl->addWidget(cl0_);
    nl->addWidget(tc_);
    auto* vr = new QHBoxLayout;
    vr->addWidget(new QLabel("variant:", naca_box_));
    variant_ = new QComboBox(naca_box_);
    variant_->addItems({"kovach_sandercock", "emery_base", "herrig_round_te"});
    variant_->setToolTip("herrig_round_te: the compressor-blade section of NACA RM L51J16 with a circular TE of radius TE_r "
                         "(Report 1368 Table I / RM L51J16 Table V thickness; TE_r 0.0015, 0.01 or 0.02 c; t/c 0.10)");
    vr->addWidget(variant_, 1);
    nl->addLayout(vr);
    te_r_ = makeTeRadiusCombo(naca_box_);
    te_r_->setVisible(false);
    nl->addWidget(te_r_);
    connect(te_r_, &QComboBox::activated, this, [this](int i) {
        layer().naca.te_radius = teRadiusOf(te_r_, i);
        changed();
    });
    te_point_ = new QLabel(naca_box_);
    te_point_->setWordWrap(true);
    te_point_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    te_point_->setToolTip("te_point_x: the TE point's x in nominal chords (the tables' 0 .. 100 % chord). BladeGen's "
                          "chord of this layer (LE to TE point) is te_point_x nominal chords. Assumed, not confirmed: a "
                          "chord from the literature for the 0.15 % section (Dunavant's 0.127 m) is the nominal chord. "
                          "TURBOlenza's planar cascade takes the nominal chord and solidity and applies the factor itself");
    te_point_->setVisible(false);
    nl->addWidget(te_point_);
    fit_ = new QPushButton("Fit custom parameters to this NACA 65 section", naca_box_);
    fit_status_ = new QLabel(naca_box_);
    fit_status_->setWordWrap(true);
    nl->addWidget(fit_);
    nl->addWidget(fit_status_);
    connect(cl0_, &Knob::changed, this, [this](double x) { layer().naca.cl0 = x; changed(); });
    connect(tc_, &Knob::changed, this, [this](double x) { layer().naca.t_max_over_c = x; changed(); });
    connect(variant_, &QComboBox::currentTextChanged, this, [this](const QString& t) {
        if (syncing_) return;
        layer().naca.variant = Naca::variant_from_string(t.toStdString());
        te_r_->setVisible(layer().naca.variant == Naca::Variant::HerrigRoundTe);
        te_point_->setVisible(false);  // until the new section is evaluated (resultUpdated)
        changed();
    });
    connect(fit_, &QPushButton::clicked, this, [this] { emit fitRequested(); });
    v->addWidget(naca_box_);
    // custom
    custom_box_ = new QGroupBox("Custom profile parameters", w);
    auto* cl = new QVBoxLayout(custom_box_);
    custom_hint_ = new QLabel(custom_box_);
    custom_hint_->setWordWrap(true);
    cl->addWidget(custom_hint_);
    auto* tabs = new QTabWidget(custom_box_);
    std::map<std::string, QVBoxLayout*> fam;
    const std::map<std::string, QString> short_name = {{"Leading edge", "LE"}, {"Trailing edge", "TE"}, {"Suction side", "SS"}};
    // LE, TE, SS: one tab per family; the PS handles and the raw law values go to the PS & Thickness tab
    QWidget* ps_page = psThicknessPage(tabs);
    for (const auto& info : Profile::param_table()) {
        QVBoxLayout* target = nullptr;
        if (info.family == "Thickness distribution") {
            target = law_layout_;
        } else if (info.family == "Pressure side") {
            target = handles_layout_;
        } else {
            if (!fam.count(info.family)) {
                auto* page = new QWidget(tabs);
                auto* pl2 = new QVBoxLayout(page);
                pl2->addWidget(new QLabel("<b>" + QString::fromStdString(info.family) + "</b>", page));
                fam[info.family] = pl2;
                const auto it = short_name.find(info.family);
                tabs->addTab(page, it != short_name.end() ? it->second : QString::fromStdString(info.family));
            }
            target = fam[info.family];
        }
        auto* k = new Knob(QString::fromStdString(info.label), info.lo, info.hi, 4, custom_box_, QString::fromStdString(info.name));
        target->addWidget(k);
        custom_.emplace_back(info.name, k);
        connect(k, &Knob::changed, this, [this, name = info.name](double x) {
            Profile::set_param(layer().custom, name, x);
            changed();
        });
    }
    law_layout_->addWidget(enforce_c1_);  // the law's continuity option, after its six values
    tabs->addTab(ps_page, "PS && Thickness");
    auto* conn = new QWidget(tabs);
    auto* cn = new QVBoxLayout(conn);
    cn->addWidget(new QLabel("<b>Edge connectors</b>", conn));
    connector_ = new QComboBox(conn);
    connector_->addItems({"Fair", "C2Parametric", "G2Legacy"});
    cn->addWidget(connector_);
    cn->addStretch(1);
    tabs->addTab(conn, "Connector");
    connect(connector_, &QComboBox::currentTextChanged, this, [this](const QString& t) {
        if (syncing_) return;
        layer().custom.connector = Profile::connector_mode_from_string(t.toStdString());
        changed();
    });
    for (auto& [f, lay] : fam) lay->addStretch(1);
    cl->addWidget(tabs);
    auto* copy = new QPushButton("Copy this layer's profile to all layers", custom_box_);
    connect(copy, &QPushButton::clicked, this, [this] {
        const auto src = layer();
        for (auto& l : s_.design.layers) {
            l.method = src.method;
            l.naca = src.naca;
            l.custom = src.custom;
            l.fitted_to = src.fitted_to;
            l.fit_rms = src.fit_rms;
        }
        changed();
    });
    v->addWidget(custom_box_);
    v->addWidget(copy);
    v->addStretch(1);
    return w;
}

QWidget* ParameterPanel::bladePage()
{
    auto* w = new QWidget(this);
    auto* f = new QFormLayout(w);
    n_blades_ = new QSpinBox(w);
    n_blades_->setRange(1, 500);
    mirror_ = new QCheckBox("suction side toward −θ", w);
    rows_ = new QSpinBox(w);
    rows_->setRange(2, 400);
    n_body_ = new QSpinBox(w);
    n_body_->setRange(8, 1000);
    n_edge_ = new QSpinBox(w);
    n_edge_->setRange(4, 400);
    clustering_ = new QDoubleSpinBox(w);
    clustering_->setRange(0.0, 10.0);
    clustering_->setSingleStep(0.25);
    for (auto* sb : {n_blades_, rows_, n_body_, n_edge_}) sb->setKeyboardTracking(false);
    clustering_->setKeyboardTracking(false);
    f->addRow("number of blades", n_blades_);
    f->addRow("mirror", mirror_);
    f->addRow(new QLabel("<b>3-D mesh</b>", w));
    f->addRow("spanwise rows", rows_);
    f->addRow("points per side body", n_body_);
    f->addRow("points per half edge", n_edge_);
    f->addRow("hub / tip clustering (tanh d)", clustering_);
    connect(n_blades_, &QSpinBox::valueChanged, this, [this](int n) { s_.design.n_blades = n; changed(); });
    connect(mirror_, &QCheckBox::toggled, this, [this](bool on) { s_.design.mirror = on; changed(); });
    connect(rows_, &QSpinBox::valueChanged, this, [this](int n) { s_.design.mesh.n_rows = n; changed(); });
    connect(n_body_, &QSpinBox::valueChanged, this, [this](int n) { s_.design.mesh.n_body = n; changed(); });
    connect(n_edge_, &QSpinBox::valueChanged, this, [this](int n) { s_.design.mesh.n_edge = n; changed(); });
    connect(clustering_, &QDoubleSpinBox::valueChanged, this, [this](double x) { s_.design.mesh.row_clustering = x; changed(); });
    return w;
}

void ParameterPanel::updateEnabled()
{
    const bool point = s_.design.restagger.axis == Design::Restagger::Axis::Point;
    restagger_chord_->setEnabled(!point);
    restagger_z_->setEnabled(point);
    restagger_theta_->setEnabled(point);
    const bool ref = s_.design.stacking.mode == Design::Stacking::Mode::ReferencePoint;
    for (QWidget* x : std::initializer_list<QWidget*>{stacking_ref_, stacking_z_, stacking_theta_, stacking_take_, chord_scale_}) x->setEnabled(ref);
    theta_le_->setEnabled(!ref);
    theta_le_->setToolTip(ref ? "not used: the sections are stacked on the reference point (θ_ref on the meridional page)" : QString());
    const auto& l = layer();
    naca_box_->setEnabled(l.method != Design::Method::Custom);
    fit_->setEnabled(l.method == Design::Method::Naca65Custom);
    custom_box_->setEnabled(l.uses_custom());
    if (l.method == Design::Method::Naca65) custom_hint_->setText("The layer is the NACA 65 section; choose Custom or NACA 65 + Custom to edit these.");
    else if (l.method == Design::Method::Naca65Custom && !l.fitted_to) custom_hint_->setText("Press Fit to start the custom parameters from the NACA 65 section.");
    else if (l.method == Design::Method::Naca65Custom)
        custom_hint_->setText(QString("Fitted to NACA 65-(%1 A10) %2 (%3), RMS %4 % chord; now editable.")
                                  .arg(l.fitted_to->cl0).arg(l.fitted_to->t_max_over_c)
                                  .arg(QString::fromStdString(Naca::to_string(l.fitted_to->variant))).arg(100.0 * l.fit_rms, 0, 'f', 4));
    else custom_hint_->setText("Custom profile: every knob by family.");
}

void ParameterPanel::sync()
{
    cancelPhysicalEdit();
    // the status lines belong to the last action on the shown layer
    if (phys_status_) phys_status_->clear();
    if (ps_status_) ps_status_->clear();
    syncing_ = true;
    const auto& m = s_.design.meridional;
    auto setWall = [](Wall& W, const Blade::WallPoints& p, Blade::WallLaw law) {
        W.z_le->setValue(p.z_le);
        W.r_le->setValue(p.r_le);
        W.z_te->setValue(p.z_te);
        W.r_te->setValue(p.r_te);
        W.bell->setChecked(law == Blade::WallLaw::BellMehta);
        W.linear->setChecked(law == Blade::WallLaw::Linear);
    };
    setWall(hub_, m.hub, m.hub_law);
    setWall(casing_, m.casing, m.casing_law);
    ext_in_->setValue(m.inlet_extension);
    ext_out_->setValue(m.outlet_extension);
    const auto& rs = s_.design.restagger;
    restagger_->setValue(rs.angle_deg);
    restagger_axis_->setCurrentIndex(static_cast<int>(rs.axis));
    restagger_chord_->setValue(rs.chord_fraction);
    restagger_z_->setValue(rs.z);
    restagger_theta_->setValue(rs.theta_deg);
    const auto& st = s_.design.stacking;
    stacking_mode_->setCurrentIndex(st.mode == Design::Stacking::Mode::Edges ? 0 : st.variant == Design::Stacking::Variant::SameZTheta ? 1 : 2);
    stacking_ref_->setCurrentIndex(static_cast<int>(st.reference));
    stacking_z_->setValue(st.z_ref);
    stacking_theta_->setValue(st.theta_ref_deg);
    if (auto* b = layers_->button(s_.active_layer)) b->setChecked(true);
    const auto& l = layer();
    method_->setCurrentIndex(static_cast<int>(l.method));
    stagger_->setValue(l.stagger_deg);
    theta_le_->setValue(l.theta_le_deg);
    solidity_->setValue(l.solidity);
    chord_scale_->setValue(l.chord_scale);
    cl0_->setValue(l.naca.cl0);
    tc_->setValue(l.naca.t_max_over_c);
    variant_->setCurrentText(QString::fromStdString(Naca::to_string(l.naca.variant)));
    setTeRadiusCombo(te_r_, l.naca.te_radius);
    te_r_->setVisible(l.naca.variant == Naca::Variant::HerrigRoundTe);
    refreshTePoint();
    for (auto& [name, k] : custom_) k->setValue(Profile::get_param(l.custom, name));
    for (std::size_t i = 0; i < ps_ctrl_.size(); ++i) {
        ps_ctrl_[i]->setEnabled(i < l.custom.ps.mprime_ctrl.size());
        if (i < l.custom.ps.mprime_ctrl.size()) ps_ctrl_[i]->setValue(l.custom.ps.mprime_ctrl[i]);
    }
    connector_->setCurrentText(QString::fromStdString(Profile::to_string(l.custom.connector)));
    enforce_c1_->setChecked(l.custom.thickness.enforce_c1);
    n_blades_->setValue(s_.design.n_blades);
    mirror_->setChecked(s_.design.mirror);
    rows_->setValue(s_.design.mesh.n_rows);
    n_body_->setValue(s_.design.mesh.n_body);
    n_edge_->setValue(s_.design.mesh.n_edge);
    clustering_->setValue(s_.design.mesh.row_clustering);
    updateEnabled();
    updatePsModeUi();
    syncing_ = false;
    refreshPhysical();
    refreshPsOffsets();
}

void ParameterPanel::takeStackingPoint()
{
    // the hub's reference point before the re-stagger (the re-staggered one would turn again on every press)
    const auto R = s_.result;
    if (!R || R->layers.empty() || !R->layers.front().section) return;
    auto& st = s_.design.stacking;
    try {
        const Blade::FlowPath fp(s_.design.meridional);
        const Math::Vec2 p = Design::hub_reference_point(s_.design, fp, *R->layers.front().section, st.reference);
        st.z_ref = p.x();
        st.theta_ref_deg = Math::rad2deg(p.y());
    } catch (const std::exception&) {
        return;  // the current design cannot be placed: keep Z_ref, theta_ref
    }
    const bool was = syncing_;
    syncing_ = true;
    stacking_z_->setValue(st.z_ref);
    stacking_theta_->setValue(st.theta_ref_deg);
    syncing_ = was;
}

// ── PS & Thickness tab ───────────────────────────────────────────────────────

QWidget* ParameterPanel::psThicknessPage(QWidget* parent)
{
    auto* page = new QWidget(parent);
    auto* v = new QVBoxLayout(page);
    v->addWidget(new QLabel("<b>Pressure side and thickness</b>", page));

    // A. construction method
    auto* mrow = new QHBoxLayout;
    mrow->addWidget(new QLabel("construction:", page));
    ps_mode_ = new QComboBox(page);
    ps_mode_->setObjectName("ps_mode");
    ps_mode_->addItems({"Thickness Law", "Direct Offsets"});
    ps_mode_->setToolTip("how the normal offsets d_k of the free PS control points are set: by the thickness law, d_k = t(ξ_k), "
                         "or stored directly; the PS spline, its handles and the connectors are the same in both");
    mrow->addWidget(ps_mode_, 1);
    v->addLayout(mrow);
    ps_hint_ = new QLabel(page);
    ps_hint_->setWordWrap(true);
    v->addWidget(ps_hint_);
    ps_status_ = new QLabel(page);
    ps_status_->setObjectName("ps_status");
    ps_status_->setWordWrap(true);
    v->addWidget(ps_status_);
    connect(ps_mode_, &QComboBox::currentIndexChanged, this, [this](int i) {
        if (syncing_ || i < 0) return;
        requestPsMode(i == 1 ? Profile::PsMode::DirectOffsets : Profile::PsMode::ThicknessLaw);
    });

    // B. physical thickness (measured on the finished profile; editing one solves for it)
    phys_box_ = new QGroupBox("Physical thickness (measured: inscribed circle, chord frame)", page);
    auto* g = new QGridLayout(phys_box_);
    const char* labels[4] = {"actual t_max / c", "its position, chord-frame x/c", "t / c at x/c", "t / c at x/c"};
    const char* names[4] = {"phys_t_max", "phys_x_max", "phys_t_le", "phys_t_te"};
    const char* x_tip = "chord-frame position x/c of the actual maximum (parabola vertex).  Editing it solves for the construction "
                        "with the current t_max as the second target.  The thickness plot's default axis is the meridional chord "
                        "fraction; the side-by-side button switches it to chord-frame x/c";
    const char* tips[4] = {"maximum inscribed-circle diameter of the finished profile (parabola vertex through the plotted maximum and its "
                           "neighbours).  Editing it solves for the construction with the current position as the second target",
                           x_tip, "inscribed-circle thickness at the LE-side station (measured, read-only)",
                           "inscribed-circle thickness at the TE-side station (measured, read-only)"};
    for (int k = 0; k < 4; ++k) {
        const auto uk = static_cast<std::size_t>(k);
        auto* lab = new QLabel(labels[k], phys_box_);
        lab->setToolTip(tips[k]);
        auto* sb = new QDoubleSpinBox(phys_box_);
        sb->setObjectName(names[k]);
        sb->setRange(0.0, 1.0);
        sb->setDecimals(k == 1 ? 5 : 6);
        sb->setSingleStep(k == 1 ? 0.005 : 0.0005);
        sb->setKeyboardTracking(false);
        sb->setSpecialValueText("-");  // the minimum shows as "-" when no value applies (NACA 65 layer)
        sb->setToolTip(tips[k]);
        phys_[uk] = sb;
        if (k < 2) {
            g->addWidget(lab, k, 0);
            g->addWidget(sb, k, 1);
        } else {
            sb->setReadOnly(true);
            sb->setButtonSymbols(QAbstractSpinBox::NoButtons);
            phys_rows_lab_[uk - 2] = lab;
        }
    }
    // a committed edit solves: Enter / focus-out at once, an arrow step (or held arrow) once after the last step
    phys_timer_ = new QTimer(this);
    phys_timer_->setSingleShot(true);
    phys_timer_->setInterval(350);
    connect(phys_timer_, &QTimer::timeout, this, [this] { solvePhysical(); });
    for (std::size_t k = 0; k < 2; ++k) {
        connect(phys_[k], &QDoubleSpinBox::valueChanged, this, [this, k] {
            if (syncing_) return;
            edited_[k] = true;  // a user edit since the last refresh: only this may solve
            phys_timer_->start();
        });
        connect(phys_[k], &QDoubleSpinBox::editingFinished, this, [this] {
            if (syncing_ || solving_) return;  // the clearFocus() of a running solve emits it again
            phys_timer_->stop();
            solvePhysical();
        });
    }
    // the LE / TE station thicknesses: secondary, read-only, collapsed
    stations_toggle_ = new QToolButton(phys_box_);
    stations_toggle_->setText("LE / TE station thickness (read-only)");
    stations_toggle_->setCheckable(true);
    stations_toggle_->setToolButtonStyle(Qt::ToolButtonTextBesideIcon);
    stations_toggle_->setArrowType(Qt::RightArrow);
    stations_toggle_->setAutoRaise(true);
    g->addWidget(stations_toggle_, 2, 0, 1, 3);
    stations_box_ = new QWidget(phys_box_);
    auto* sg = new QGridLayout(stations_box_);
    sg->setContentsMargins(12, 0, 0, 0);
    x_le_ = new QDoubleSpinBox(stations_box_);
    x_te_ = new QDoubleSpinBox(stations_box_);
    x_le_->setObjectName("phys_x_le");
    x_te_->setObjectName("phys_x_te");
    for (auto* s : {x_le_, x_te_}) {
        s->setRange(0.01, 0.99);
        s->setDecimals(3);
        s->setSingleStep(0.01);
        s->setKeyboardTracking(false);
        s->setToolTip("chord-frame station x/c of this thickness (kept for this session, not saved)");
    }
    x_le_->setValue(0.10);
    x_te_->setValue(0.90);
    for (auto* s : {x_le_, x_te_})
        connect(s, &QDoubleSpinBox::valueChanged, this, [this] {
            if (!syncing_) refreshPhysical();
        });
    sg->addWidget(phys_rows_lab_[0], 0, 0);
    sg->addWidget(x_le_, 0, 1);
    sg->addWidget(phys_[2], 0, 2);
    sg->addWidget(phys_rows_lab_[1], 1, 0);
    sg->addWidget(x_te_, 1, 1);
    sg->addWidget(phys_[3], 1, 2);
    g->addWidget(stations_box_, 3, 0, 1, 3);
    stations_box_->setVisible(false);
    connect(stations_toggle_, &QToolButton::toggled, this, [this](bool on) {
        stations_box_->setVisible(on);
        stations_toggle_->setArrowType(on ? Qt::DownArrow : Qt::RightArrow);
    });
    phys_status_ = new QLabel(phys_box_);
    phys_status_->setObjectName("phys_status");
    phys_status_->setWordWrap(true);
    g->addWidget(phys_status_, 4, 0, 1, 3);
    auto* both = new QPushButton("Thickness + section side by side", phys_box_);
    both->setToolTip("opens (or raises) the \"Thickness, Current Layer\" and \"Profile Section (chord frame)\" views, left and right, "
                     "and switches the thickness view's horizontal axis to chord-frame x/c");
    connect(both, &QPushButton::clicked, this, [this] { emit thicknessSectionWanted(); });
    g->addWidget(both, 5, 0, 1, 3);
    v->addWidget(phys_box_);

    // C. the PS handles (their knobs come from param_table)
    auto* hb = new QGroupBox("Pressure-side handles", page);
    handles_layout_ = new QVBoxLayout(hb);
    v->addWidget(hb);

    // D. the free PS control points: station and normal offset
    auto* fb = new QGroupBox("Free pressure-side control points", page);
    auto* fg = new QGridLayout(fb);
    fg->addWidget(new QLabel("station m′", fb), 0, 0);
    ps_off_head_ = new QLabel(fb);
    fg->addWidget(ps_off_head_, 0, 1);
    for (int i = 0; i < 3; ++i) {
        const auto ui = static_cast<std::size_t>(i);
        auto* k = new Knob(QString("point %1").arg(i + 1), 0.02, 0.98, 4, fb, "ps.mprime_ctrl");
        fg->addWidget(k, i + 1, 0);
        ps_ctrl_.push_back(k);
        connect(k, &Knob::changed, this, [this, i, k](double x) {
            auto& c = layer().custom.ps.mprime_ctrl;
            if (static_cast<std::size_t>(i) >= c.size()) return;
            if (layer().custom.ps.mode == Profile::PsMode::DirectOffsets) {
                // a direct-offset station keeps its offset; ordering and spacing are kept, not clamped
                auto st = c;
                st[static_cast<std::size_t>(i)] = x;
                auto why = Profile::ps_station_problem(st);
                if (why.empty()) {
                    auto trial = layer().custom;
                    trial.ps.mprime_ctrl = st;
                    why = geometryProblem(layer().custom, trial);
                }
                if (!why.empty()) {
                    showPsStatus("refused: " + QString::fromStdString(why), true);
                    k->setValue(c[static_cast<std::size_t>(i)]);
                    return;
                }
                ps_status_->clear();
            }
            c[static_cast<std::size_t>(i)] = x;
            changed();
        });
        auto* d = new QDoubleSpinBox(fb);
        d->setObjectName(QString("ps_offset_%1").arg(i + 1));
        d->setRange(-1.0, 1.0);  // widened to any stored value (refreshPsOffsets): never clamped
        d->setDecimals(6);
        d->setSingleStep(0.0005);
        d->setKeyboardTracking(false);
        d->setMinimumWidth(96);
        ps_off_[ui] = d;
        fg->addWidget(d, i + 1, 1);
        connect(d, &QDoubleSpinBox::valueChanged, this, [this, ui](double x) {
            if (syncing_) return;
            auto& p = layer().custom;
            if (p.ps.mode != Profile::PsMode::DirectOffsets || ui >= p.ps.offsets.size()) return;
            auto trial = p;
            trial.ps.offsets[ui] = x;  // its station stays; no other point moves
            const auto why = geometryProblem(p, trial);
            if (!why.empty()) {
                showPsStatus("refused: " + QString::fromStdString(why), true);
                const QSignalBlocker b(ps_off_[ui]);
                ps_off_[ui]->setValue(p.ps.offsets[ui]);
                return;
            }
            ps_status_->clear();
            p = trial;
            changed();
        });
    }
    v->addWidget(fb);

    // E. the raw thickness-law values (Thickness Law only, collapsed)
    adv_toggle_ = new QToolButton(page);
    adv_toggle_->setText("Advanced thickness-law parameters (raw construction values)");
    adv_toggle_->setCheckable(true);
    adv_toggle_->setToolButtonStyle(Qt::ToolButtonTextBesideIcon);
    adv_toggle_->setArrowType(Qt::RightArrow);
    adv_toggle_->setAutoRaise(true);
    v->addWidget(adv_toggle_);
    adv_box_ = new QGroupBox(page);
    law_layout_ = new QVBoxLayout(adv_box_);
    auto* note = new QLabel("Control-polygon values of the law t(ξ), not the measured thickness above.", adv_box_);
    note->setWordWrap(true);
    law_layout_->addWidget(note);
    enforce_c1_ = new QCheckBox("derive shape_te so |dt/dξ| matches at the peak", adv_box_);
    connect(enforce_c1_, &QCheckBox::toggled, this, [this](bool on) {
        if (syncing_) return;
        layer().custom.thickness.enforce_c1 = on;
        changed();
    });
    v->addWidget(adv_box_);
    adv_box_->setVisible(false);
    connect(adv_toggle_, &QToolButton::toggled, this, [this](bool on) {
        adv_toggle_->setArrowType(on ? Qt::DownArrow : Qt::RightArrow);
        updatePsModeUi();
    });
    v->addStretch(1);
    return page;
}

void ParameterPanel::updatePsModeUi()
{
    if (!ps_mode_) return;
    const auto& l = layer();
    const bool direct = l.uses_custom() && l.custom.ps.mode == Profile::PsMode::DirectOffsets;
    {
        const QSignalBlocker b(ps_mode_);
        ps_mode_->setCurrentIndex(direct ? 1 : 0);
    }
    ps_hint_->setText(direct ? "Q_k = S(u_k) + d_k n_k: every free point has its own station and normal offset (drag it in 2-D)."
                             : "Q_k = S(u_k) + t(ξ_k) n_k: the offsets follow the thickness law at the stations.");
    ps_off_head_->setText(direct ? "normal offset d / c" : "offset d / c (law, read-only)");
    for (auto* d : ps_off_) {
        d->setReadOnly(!direct);
        d->setButtonSymbols(direct ? QAbstractSpinBox::UpDownArrows : QAbstractSpinBox::NoButtons);
        d->setToolTip(direct ? "normal offset of this PS control point from the SS point of its station (not the thickness)"
                             : "the thickness law at this station: the normal offset of the control point (not the thickness)");
    }
    adv_toggle_->setVisible(!direct);
    adv_box_->setVisible(!direct && adv_toggle_->isChecked());
}

void ParameterPanel::refreshPsOffsets()
{
    if (ps_off_[0] == nullptr) return;
    const auto& l = layer();
    std::vector<double> d;
    if (l.uses_custom()) {
        try {
            d = Profile::ps_offsets(l.custom);
        } catch (const std::exception&) {
            d.clear();
        }
    }
    for (std::size_t i = 0; i < ps_off_.size(); ++i) {
        auto* sb = ps_off_[i];
        const bool typing = sb->hasFocus() && sb->cleanText() != sb->textFromValue(sb->value());
        sb->setEnabled(i < d.size());
        if (i >= d.size() || typing) continue;
        const QSignalBlocker b(sb);
        if (d[i] < sb->minimum() || d[i] > sb->maximum()) sb->setRange(std::min(sb->minimum(), d[i]), std::max(sb->maximum(), d[i]));
        sb->setValue(d[i]);
    }
}

void ParameterPanel::requestPsMode(Profile::PsMode m)
{
    auto& l = layer();
    if (!l.uses_custom() || l.custom.ps.mode == m) return;
    cancelPhysicalEdit();  // a pending physical edit must not solve while the dialog is open
    if (m == Profile::PsMode::DirectOffsets) {
        applyPsMode(m, false);
        return;
    }
    // Offsets -> Law: no exact reverse; the user chooses, and the geometry may change
    bool fit_ok = false;
    QString fit_text;
    try {
        fit_text = QString::fromStdString(Profile::fit_law_to_direct_offsets(l.custom).message);
        fit_ok = true;
    } catch (const std::exception& e) {
        fit_text = QString("the law cannot be fitted: %1").arg(e.what());
    }
    if (dialog_answer_ >= 0) {  // self-test: the answer without the modal dialog
        const int a = dialog_answer_;
        if (a == 0 && fit_ok) applyPsMode(m, true);
        else if (a == 1) applyPsMode(m, false);
        else updatePsModeUi();
        return;
    }
    QMessageBox box(QMessageBox::Warning, "Thickness Law", "Switching to the thickness law may change the geometry.", QMessageBox::NoButton, this);
    box.setInformativeText(QString("Fit the law to the current offsets (%1), or use the stored law parameters (the offsets are set by the law "
                                   "again).  The direct offsets are kept in the layer for a switch back.").arg(fit_text));
    auto* b_fit = box.addButton("Fit the law to the offsets", QMessageBox::AcceptRole);
    auto* b_old = box.addButton("Use the stored law parameters", QMessageBox::DestructiveRole);
    box.addButton(QMessageBox::Cancel);
    b_fit->setEnabled(fit_ok);
    box.exec();
    if (box.clickedButton() == b_fit && fit_ok) applyPsMode(m, true);
    else if (box.clickedButton() == b_old) applyPsMode(m, false);
    else updatePsModeUi();  // cancelled: the selector shows the layer's mode again
}

void ParameterPanel::applyPsMode(Profile::PsMode m, bool fit_law)
{
    auto& l = layer();
    if (!l.uses_custom() || l.custom.ps.mode == m) return;
    QString msg;
    if (m == Profile::PsMode::DirectOffsets) {
        l.custom = Profile::law_to_direct_offsets(l.custom);
        msg = "<span style='color:#1e8449'>Direct offsets from the thickness law: the geometry is unchanged.</span>";
    } else if (fit_law) {
        try {
            const auto fit = Profile::fit_law_to_direct_offsets(l.custom);
            l.custom = fit.params;
            msg = QString("<span style='color:%1'>Thickness law fitted to the offsets: %2.</span>")
                      .arg(fit.converged ? "#1e8449" : "#b9770e", QString::fromStdString(fit.message));
        } catch (const std::exception& e) {
            showPsStatus(QString("the law cannot be fitted (%1): the layer stays in Direct Offsets").arg(e.what()), true);
            updatePsModeUi();
            return;
        }
    } else {
        l.custom.ps.mode = Profile::PsMode::ThicknessLaw;
        msg = "<span style='color:#b9770e'>Thickness law with its stored parameters: the geometry may have changed.</span>";
    }
    sync();  // also cancels a pending physical edit
    ps_status_->setText(msg);
    changed();
}

void ParameterPanel::showPsStatus(const QString& text, bool error)
{
    if (ps_status_) ps_status_->setText(QString("<span style='color:%1'>%2</span>").arg(error ? "#c0392b" : "#1e8449", text.toHtmlEscaped()));
}

std::string ParameterPanel::geometryProblem(const Profile::ProfileParams& before, const Profile::ProfileParams& after)
{
    try {
        const auto errs = Profile::new_geometry_errors(before, after);
        if (errs.empty()) return {};
        std::string s = "the profile would fail the geometry checks (";
        for (std::size_t i = 0; i < errs.size(); ++i) s += (i ? ", " : "") + errs[i];
        return s + ")";
    } catch (const std::exception& e) {
        return std::string("the profile cannot be built (") + e.what() + ")";
    }
}

QString ParameterPanel::physicalUnavailable() const
{
    const auto& l = s_.design.layers[static_cast<std::size_t>(std::clamp(s_.active_layer, 0, static_cast<int>(s_.design.layers.size()) - 1))];
    if (!l.uses_custom()) return "The layer is a NACA 65 section: the physical thickness is edited on Custom profiles.";
    if (l.custom.ps.mode == Profile::PsMode::ThicknessLaw && l.custom.ps.mprime_ctrl.size() != 3)
        return QString("The profile has %1 PS control stations: the thickness-law solve needs exactly three.").arg(l.custom.ps.mprime_ctrl.size());
    if (l.custom.ps.mode == Profile::PsMode::DirectOffsets && l.custom.ps.mprime_ctrl.size() < 2)
        return "The direct-offset solve needs at least two PS stations.";
    return {};
}

void ParameterPanel::refreshPhysical()
{
    if (!physical_) return;
    const QString why = physicalUnavailable();
    for (auto* sb : phys_) sb->setEnabled(why.isEmpty());
    if (!why.isEmpty()) {
        for (auto* sb : phys_) {
            const QSignalBlocker b(sb);
            sb->setValue(sb->minimum());  // shows "-"
        }
        phys_status_->setText(why);
        return;
    }
    try {
        const auto m = Profile::measure_physical_thickness(layer().custom, x_le_->value(), x_te_->value());
        const std::array<double, 4> v = {m.t_max, m.x_max, m.t_le, m.t_te};
        for (std::size_t k = 0; k < 4; ++k) {
            // a target field with an uncommitted edit keeps it: a step waiting for its debounce, or
            // text typed but not yet entered (an unedited field with focus is refreshed)
            if (k < 2) {
                auto* sb = phys_[k];
                const bool typing = sb->hasFocus() && sb->value() != sb->minimum() && sb->cleanText() != sb->textFromValue(sb->value());
                if (edited_[k] || typing) continue;
            }
            const QSignalBlocker b(phys_[k]);
            phys_[k]->setValue(v[k]);
        }
        shown_ = {std::round(m.t_max * 1e6) / 1e6, std::round(m.x_max * 1e5) / 1e5};  // as the fields round them
        QStringList notes;
        if (m.station_in_nose_le)
            notes << QString("t*_LE: x/c %1 lies in the LE nose (first inscribed circle at x/c %2): a ramp, not a measurement.")
                         .arg(x_le_->value(), 0, 'f', 3).arg(m.circle_x_first, 0, 'f', 4);
        if (m.station_in_nose_te)
            notes << QString("t*_TE: x/c %1 lies in the TE nose (last inscribed circle at x/c %2): a ramp, not a measurement.")
                         .arg(x_te_->value(), 0, 'f', 3).arg(m.circle_x_last, 0, 'f', 4);
        if (!notes.isEmpty()) phys_status_->setText("<span style='color:#b9770e'>" + notes.join(" ") + "</span>");
    } catch (const std::exception& e) {
        phys_status_->setText(QString("<span style='color:#c0392b'>cannot measure the profile: %1</span>").arg(e.what()));
    }
}

void ParameterPanel::resultUpdated()
{
    refreshPhysical();
    refreshPsOffsets();
    refreshTePoint();
}

void ParameterPanel::refreshTePoint()
{
    // the NACA section readout: herrig_round_te's TE point and the nominal chord of the evaluated layer
    const auto& l = layer();
    const auto R = s_.result;
    const auto k = static_cast<std::size_t>(std::clamp(s_.active_layer, 0, static_cast<int>(s_.design.layers.size()) - 1));
    const bool herrig = !l.uses_custom() && l.naca.variant == Naca::Variant::HerrigRoundTe;
    if (!herrig || !R || k >= R->layers.size() || !R->layers[k].section) {
        te_point_->setVisible(false);
        return;
    }
    const auto& L = R->layers[k];
    const double x = L.section->te_point_x;
    te_point_->setText(QString("TE point x = %1 c_nom: chord LE → TE point %2 mm = %1 × nominal chord %3 mm")
                           .arg(x, 0, 'f', 7)
                           .arg(L.chord, 0, 'g', 7)
                           .arg(L.chord / x, 0, 'g', 7));
    te_point_->setVisible(true);
}

void ParameterPanel::cancelPhysicalEdit()
{
    if (phys_timer_) phys_timer_->stop();
    edited_ = {false, false};
}

void ParameterPanel::solvePhysical()
{
    if (solving_ || !physical_ || !physicalUnavailable().isEmpty()) return;
    // only a user edit since the last refresh solves, and only when it changed a target (a focus-out
    // without an edit, a stale field after a drag, or the debounce after Enter do not)
    if (!edited_[0] && !edited_[1]) return;
    if (phys_[0]->value() == shown_[0] && phys_[1]->value() == shown_[1]) {
        edited_ = {false, false};
        return;
    }
    struct Guard  // no re-entry while solving (clearFocus() below emits editingFinished)
    {
        bool& b;
        explicit Guard(bool& x) : b(x) { b = true; }
        ~Guard() { b = false; }
        Guard(const Guard&) = delete;
        Guard& operator=(const Guard&) = delete;
    } guard(solving_);
    phys_timer_->stop();
    edited_ = {false, false};
    ++physical_solves_;
    auto& l = layer();
    Profile::PhysicalThickness t;
    t.t_max = phys_[0]->value();
    t.x_max = phys_[1]->value();
    t.x_le = x_le_->value();
    t.x_te = x_te_->value();
    QElapsedTimer clock;
    clock.start();
    QApplication::setOverrideCursor(Qt::WaitCursor);
    Profile::PhysicalSolveResult r;
    QString error;
    try {
        r = Profile::solve_physical_thickness(l.custom, t);
    } catch (const std::exception& e) {
        error = e.what();
    }
    QApplication::restoreOverrideCursor();
    if (!error.isEmpty() || !r.converged) {
        // refused: the parameters stay; the fields return to the achieved values
        phys_status_->setText(QString("<span style='color:#c0392b'>%1</span>").arg(error.isEmpty() ? QString::fromStdString(r.message) : error));
        for (auto* sb : {phys_[0], phys_[1]}) sb->clearFocus();
        refreshPhysical();
        return;
    }
    l.custom = r.params;
    QString msg = QString::fromStdString(r.message) + QString(" (%1 ms)").arg(clock.elapsed());
    const bool plain = r.new_warnings.empty() && r.status == Profile::PhysicalSolveStatus::Converged;
    phys_status_->setText(QString("<span style='color:%1'>%2</span>").arg(plain ? "#1e8449" : "#b9770e", msg));
    {
        const bool was = syncing_;
        syncing_ = true;
        for (auto& [name, k] : custom_) k->setValue(Profile::get_param(l.custom, name));
        syncing_ = was;
    }
    for (auto* sb : {phys_[0], phys_[1]}) sb->clearFocus();
    refreshPhysical();
    refreshPsOffsets();
    changed();
}

void ParameterPanel::setFitStatus(const QString& t, bool running)
{
    fit_status_->setText(t);
    fit_->setEnabled(!running && layer().method == Design::Method::Naca65Custom);
}

}  // namespace Designer
