// bladegen_designer: the BladeGen desktop designer (Qt Widgets, MDI).
//
//   bladegen_designer [design.json] [--screenshot out.png] [--self-test out_dir]
//                     [--turbolenza-self-test out_dir [--turbolenza-passes n]]
//
// --screenshot  evaluates the design, renders the default layout and writes the window image
// --self-test   additionally cycles every view content over every layer, writes one image per
//               content to out_dir and exits non-zero when a view fails (CI, offscreen)
// --turbolenza-self-test  opens the TURBOlenza window, takes the Mid layer, generates a
//               very_coarse mesh, runs a short solve (20 passes), opens the post-processing
//               views and saves their PNGs and the exported run into out_dir
#include "DesignerWindow.hpp"
#include "ParameterPanel.hpp"
#include "PlotWidget.hpp"
#include "design/BladeDesign.hpp"
#include "profile/PhysicalThickness.hpp"
#include "profile/Profile2D.hpp"
#include "OcctView.hpp"
#include "turbolenza/TurbolenzaWindow.hpp"

#include <QApplication>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QElapsedTimer>
#include <QKeyEvent>
#include <QLabel>
#include <QLineEdit>
#include <QPushButton>
#include <QMdiSubWindow>
#include <QSet>
#include <QTabWidget>
#include <QToolBox>
#include <QCommandLineParser>
#include <QDir>
#include <QImage>
#include <QTimer>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

int main(int argc, char** argv)
{
    QApplication app(argc, argv);
    QApplication::setApplicationName("BladeGen Designer");
    QApplication::setApplicationVersion(BLADEGEN_VERSION);
    QApplication::setStyle("Fusion");
    QCommandLineParser cli;
    cli.setApplicationDescription("BladeGen designer: meridional channel, five layers, conformal 3-D blade");
    cli.addHelpOption();
    cli.addVersionOption();
    cli.addPositionalArgument("design", "design file (bladegen-design-3 or -2, or a v1.0.1 bladegen-design-1)");
    QCommandLineOption shot("screenshot", "write the window image and exit", "png");
    QCommandLineOption self("self-test", "render every view content and exit", "dir");
    QCommandLineOption tl_self("turbolenza-self-test", "run the TURBOlenza window's self-test and exit", "dir");
    QCommandLineOption tl_passes("turbolenza-passes", "passes of the TURBOlenza self-test solve (default 20)", "n", "20");
    cli.addOption(shot);
    cli.addOption(self);
    cli.addOption(tl_self);
    cli.addOption(tl_passes);
    cli.process(app);

    Designer::DesignerWindow w;
    if (!cli.positionalArguments().isEmpty() && !w.openDesign(cli.positionalArguments().front(), cli.isSet(shot) || cli.isSet(self) || cli.isSet(tl_self))) return 2;
    w.show();
    if (cli.isSet(tl_self)) {
        w.settle();
        auto* tw = w.openTurbolenza();
        return tw->selfTest(cli.value(tl_self), std::max(1, cli.value(tl_passes).toInt()));
    }
    if (cli.isSet(self)) {
        const QString dir = cli.value(self);
        QDir().mkpath(dir);
        w.settle();
        const auto R = w.session().result;
        if (!R || !R->ok()) {
            std::fprintf(stderr, "self-test: the design did not evaluate\n");
            return 3;
        }
        auto views = w.views();
        if (views.isEmpty()) return 4;
        auto* v = views.front();
        int n = 0;
        for (const auto& grp : Designer::contentGroups())
            for (auto c : grp)
                for (int k = 0; k < static_cast<int>(w.session().design.layers.size()); ++k) {
                    v->layer = k;
                    v->setContent(c);
                    QApplication::processEvents();
                    const QImage img = v->image();
                    if (img.isNull() || img.width() < 10) {
                        std::fprintf(stderr, "self-test: empty image for %s\n", qPrintable(Designer::contentName(c)));
                        return 5;
                    }
                    if (k == 2) img.save(QString("%1/view_%2.png").arg(dir).arg(static_cast<int>(c), 2, 10, QChar('0')));
                    ++n;
                }
        // the Blade Sections view in its three coordinate systems (maximised: readable images)
        auto* vsub = qobject_cast<QMdiSubWindow*>(v->parentWidget());
        if (vsub) vsub->showMaximized();
        for (const auto sc : {Designer::SectionCoords::MRTheta, Designer::SectionCoords::ZRTheta, Designer::SectionCoords::XYAxial}) {
            v->sections = sc;
            v->setContent(Designer::Content::BladeSections);
            QApplication::processEvents();
            const QImage img = v->image();
            if (img.isNull() || img.width() < 10) {
                std::fprintf(stderr, "self-test: empty Blade Sections image (coordinates %d)\n", static_cast<int>(sc));
                return 18;
            }
            img.save(QString("%1/sections_%2.png").arg(dir).arg(static_cast<int>(sc)));
            ++n;
        }
        v->sections = Designer::SectionCoords::MRTheta;
        if (vsub) {
            vsub->showNormal();
            w.gridLayout(6);
        }
        // a geometry change must reach the views
        const double before = w.session().result->layers[2].beta_le;
        w.session().design.layers[2].stagger_deg += 3.0;
        w.submit();
        w.settle();
        const double after = w.session().result->layers[2].beta_le;
        if (std::abs(after - before - 3.0) > 1e-6) {
            std::fprintf(stderr, "self-test: a stagger change of 3 deg moved beta_LE by %g\n", after - before);
            return 7;
        }
        // dragging the free SS control point CP2 of the mid layer moves ss.ctrl2
        v->layer = 2;
        v->setContent(Designer::Content::ProfileSection);
        v->simulateDrag(Designer::ContentView::kSsHandle + 2, QPointF(0.48, 0.11));
        const auto& c = w.session().design.layers[2].custom.ss;
        if (std::abs(c.ctrl2_mprime - 0.48) > 1e-12 || std::abs(c.ctrl2_theta - 0.11) > 1e-12) {
            std::fprintf(stderr, "self-test: the control-point drag did not reach the design\n");
            return 8;
        }
        w.submit();
        w.settle();
        if (!w.session().result->ok()) {
            std::fprintf(stderr, "self-test: the dragged profile did not evaluate\n");
            return 9;
        }
        // re-stagger of the whole blade: every layer's beta_LE moves by the angle
        {
            std::vector<double> b0;
            for (const auto& L : w.session().result->layers) b0.push_back(L.beta_le);
            w.session().design.restagger.angle_deg = 15.0;  // large: the camber / TE placement must follow
            w.submit();
            w.settle();
            const auto& Ls = w.session().result->layers;
            for (std::size_t k = 0; k < Ls.size(); ++k)
                if (!w.session().result->ok() || std::abs(Ls[k].beta_le - b0[k] - 15.0) > 1e-9) {
                    std::fprintf(stderr, "self-test: the re-stagger did not turn layer %zu by 15 deg\n", k);
                    return 12;
                }
            v->layer = 4;  // the camber line and the TE marker follow the re-staggered section
            v->setContent(Designer::Content::BladeToBlade);
            if (auto* s = qobject_cast<QMdiSubWindow*>(v->parentWidget())) s->showMaximized();
            QApplication::processEvents();
            v->image().save(dir + "/b2b_restagger_tip.png");
            if (auto* s = qobject_cast<QMdiSubWindow*>(v->parentWidget())) s->showNormal();
            w.gridLayout(6);
            w.session().design.restagger.angle_deg = 0.0;
            w.submit();
            w.settle();
        }
        // stacking on the centre of gravity: variant 1 puts every layer's centre of gravity at Z_ref,
        // variant 2 follows the stream-surface normals (the meridional view draws the stacking line)
        {
            namespace D = BladeGen::Design;
            auto& st = w.session().design.stacking;
            st = {D::Stacking::Mode::ReferencePoint, D::Stacking::Variant::SameZTheta, D::Stacking::Reference::CG, 0.5, 2.0};
            w.submit();
            w.settle();
            for (const auto& L : w.session().result->layers)
                if (!w.session().result->ok() || std::abs(L.cg_xr.x() - 0.5) > 1e-9) {
                    std::fprintf(stderr, "self-test: variant 1 did not stack the centres of gravity at Z_ref\n");
                    return 19;
                }
            v->setContent(Designer::Content::MeridionalContour);
            if (auto* s = qobject_cast<QMdiSubWindow*>(v->parentWidget())) s->showMaximized();
            QApplication::processEvents();
            v->image().save(dir + "/meridional_stacking_v1.png");
            st.variant = D::Stacking::Variant::ClosestPoint;
            w.submit();
            w.settle();
            if (!w.session().result->ok()) {
                std::fprintf(stderr, "self-test: variant 2 did not evaluate\n");
                return 20;
            }
            QApplication::processEvents();
            v->image().save(dir + "/meridional_stacking_v2.png");
            if (auto* s = qobject_cast<QMdiSubWindow*>(v->parentWidget())) s->showNormal();
            w.gridLayout(6);
            st = {};
            w.submit();
            w.settle();
        }
        // the panel: switching from the LE / TE lines keeps a re-staggered hub section, and pressing
        // "Take Z_ref, θ_ref from the current hub section" again and again changes nothing
        {
            auto& des = w.session().design;
            des.restagger.angle_deg = 4.0;
            w.submit();
            w.settle();
            const auto hub0 = w.session().result->layers.front().conformal;
            QComboBox* mode = nullptr;
            QPushButton* take = nullptr;
            for (auto* cb : w.findChildren<QComboBox*>())
                if (cb->count() > 0 && cb->itemText(0) == "prescribed LE / TE lines") mode = cb;
            for (auto* b : w.findChildren<QPushButton*>())
                if (b->text().startsWith("Take Z_ref")) take = b;
            if (!mode || !take) {
                std::fprintf(stderr, "self-test: the stacking controls were not found\n");
                return 21;
            }
            for (const int variant : {1, 2}) {
                mode->setCurrentIndex(0);
                w.submit();
                w.settle();
                mode->setCurrentIndex(variant);
                w.submit();
                w.settle();
                const auto& Rs = *w.session().result;
                double moved = Rs.ok() ? 0.0 : 1e300;
                for (std::size_t i = 0; Rs.ok() && i < hub0.size(); ++i) moved = std::max(moved, (Rs.layers.front().conformal[i] - hub0[i]).norm());
                if (moved > 1e-9) {
                    std::fprintf(stderr, "self-test: switching to variant %d moved the hub section by %g\n", variant, moved);
                    return 22;
                }
                const double z0 = des.stacking.z_ref, t0 = des.stacking.theta_ref_deg;
                for (int k = 0; k < 5; ++k) {
                    take->click();
                    w.submit();
                    w.settle();
                }
                if (std::abs(des.stacking.z_ref - z0) > 1e-9 || std::abs(des.stacking.theta_ref_deg - t0) > 1e-9) {
                    std::fprintf(stderr, "self-test: variant %d: Z_ref, theta_ref drift on repeated presses (%g, %g -> %g, %g)\n", variant,
                                 z0, t0, des.stacking.z_ref, des.stacking.theta_ref_deg);
                    return 23;
                }
            }
            mode->setCurrentIndex(0);
            des.restagger.angle_deg = 0.0;
            des.stacking = {};
            w.submit();
            w.settle();
        }
        // 3D Solid: the OCCT shapes are built; the viewer renders when OpenGL is available
        {
            v->setContent(Designer::Content::Solid3D);
            QString err = v->waitForSolid();
            if (!err.isEmpty()) {
                std::fprintf(stderr, "self-test: the 3-D solid was not built: %s\n", qPrintable(err));
                return 10;
            }
            auto* ov = v->occtView();
            if (ov->available()) {
                using P = Designer::OcctView::Part;
                using L = Designer::OcctView::Look;
                auto save = [&](const QString& name) {
                    const QImage img = v->image();
                    QSet<QRgb> colors;
                    for (int y = 0; y < img.height(); y += 3)
                        for (int x = 0; x < img.width(); x += 3) colors.insert(img.pixel(x, y));
                    img.save(dir + "/" + name);
                    return static_cast<int>(colors.size());
                };
                const int c1 = save("solid_single.png");
                v->setAnnulus(true);
                err = v->waitForSolid();
                if (!err.isEmpty()) {
                    std::fprintf(stderr, "self-test: the annulus was not built: %s\n", qPrintable(err));
                    return 11;
                }
                const int c2 = save("solid_annulus.png");
                ov->setLook(P::Hub, L::Wireframe);
                ov->setLook(P::Casing, L::Hidden);
                ov->setLook(P::Blade, L::Shaded);
                const int c3 = save("solid_annulus_wire.png");
                ov->setLook(P::Blade, L::Solid);
                ov->setLook(P::Hub, L::Solid);
                ov->setLook(P::Casing, L::Shaded);
                v->setAnnulus(false);
                (void)v->waitForSolid();
                // the exact OCCT solid
                v->setExact(true);
                err = v->waitForSolid();
                if (!err.isEmpty()) {
                    std::fprintf(stderr, "self-test: the exact OCCT solid was not built: %s\n", qPrintable(err));
                    return 15;
                }
                const int c4 = save("solid_exact.png");
                v->setExact(false);
                if (std::min({c1, c2, c3, c4}) < 50) {
                    std::fprintf(stderr, "self-test: the OCCT view rendered blank images (%d, %d, %d, %d colours)\n", c1, c2, c3, c4);
                    return 13;
                }
                std::printf("self-test: OCCT viewer renders (design mesh: single blade, annulus, wireframe; exact solid)\n");
            } else {
                v->setExact(true);  // the exact solid still builds without OpenGL
                err = v->waitForSolid();
                v->setExact(false);
                if (!err.isEmpty()) {
                    std::fprintf(stderr, "self-test: the exact OCCT solid was not built: %s\n", qPrintable(err));
                    return 15;
                }
                std::printf("self-test: OCCT viewer not available here (%s); mesh and exact solid were built\n", qPrintable(ov->unavailableReason()));
            }
            v->setContent(Designer::Content::BladeToBlade);
        }
        // the equal-size layouts: 4, 2 and 6 views
        for (const int k : {4, 2, 6}) {
            w.gridLayout(k);
            QApplication::processEvents();
            QCoreApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);
            QList<QMdiSubWindow*> subs;
            for (auto* cv : w.views())
                if (auto* s = qobject_cast<QMdiSubWindow*>(cv->parentWidget()); s && !s->isHidden()) subs << s;
            bool equal = subs.size() == k;
            for (auto* s : subs)
                equal = equal && std::abs(s->width() - subs.front()->width()) <= 1 && std::abs(s->height() - subs.front()->height()) <= 1;
            if (!equal) {
                std::fprintf(stderr, "self-test: the %d-view layout has %d views or unequal sizes\n", k, static_cast<int>(subs.size()));
                return 14;
            }
        }
        // a 3D Solid view opened after the layouts closed views still gets its viewer
        {
            auto* sv = w.addView(Designer::Content::Solid3D);
            QApplication::processEvents();
            const QString err = sv->waitForSolid();
            const bool first = v->occtView()->available();
            if (!err.isEmpty() || sv->occtView()->available() != first) {
                std::fprintf(stderr, "self-test: a new 3D Solid view failed (%s; viewer %s)\n", qPrintable(err),
                             qPrintable(sv->occtView()->unavailableReason()));
                return 16;
            }
            sv->image().save(dir + "/solid_new_view.png");
            // closing one 3D Solid view leaves the others working (they share one GL driver)
            auto* sv2 = w.addView(Designer::Content::Solid3D);
            (void)sv2->waitForSolid();
            if (auto* sub = qobject_cast<QMdiSubWindow*>(sv->parentWidget())) sub->close();
            QApplication::processEvents();
            QCoreApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);
            if (first) {
                const QImage img = sv2->image();
                QSet<QRgb> colors;
                for (int y = 0; y < img.height(); y += 3)
                    for (int x = 0; x < img.width(); x += 3) colors.insert(img.pixel(x, y));
                if (colors.size() < 50) {
                    std::fprintf(stderr, "self-test: a 3D Solid view stopped rendering after another one was closed\n");
                    return 17;
                }
            }
            w.gridLayout(6);
        }
        // the PS & Thickness tab, driven through the real widgets: physical edits committed with Enter
        // (the field really focused) solve once and keep the library's message, an arrow step solves
        // once after its debounce, a refused edit keeps the parameters, a focused unedited field never
        // solves toward a stale value after a drag, a layer switch inside the debounce does not solve;
        // Law -> Direct Offsets keeps the geometry; in Direct Offsets a physical edit changes only the
        // offsets, offsets and stations edit independently (a bad station is refused), a free PS point
        // drags in 2-D (an invalid drag is refused) and never solves; the law refit returns to Law
        {
            using BladeGen::Profile::PsMode;
            auto& des = w.session().design;
            const int k = w.session().active_layer;
            const auto saved = des.layers[static_cast<std::size_t>(k)];
            {
                auto pl = BladeGen::Design::dunavant_naca65_12a10_layer();
                pl.name = saved.name;
                pl.span = saved.span;
                des.layers[static_cast<std::size_t>(k)] = pl;
            }
            auto* panel = w.findChild<Designer::ParameterPanel*>();
            auto* psmode = w.findChild<QComboBox*>("ps_mode");
            auto* f_t = w.findChild<QDoubleSpinBox*>("phys_t_max");
            auto* f_x = w.findChild<QDoubleSpinBox*>("phys_x_max");
            auto* f_le = w.findChild<QDoubleSpinBox*>("phys_t_le");
            auto* f_d2 = w.findChild<QDoubleSpinBox*>("ps_offset_2");
            auto* status = w.findChild<QLabel*>("phys_status");
            auto* ps_status = w.findChild<QLabel*>("ps_status");
            if (!panel || !psmode || !f_t || !f_x || !f_le || !f_d2 || !status || !ps_status) {
                std::fprintf(stderr, "self-test: the PS & Thickness widgets were not found\n");
                return 24;
            }
            panel->sync();
            w.submit();
            w.settle();
            auto& lay = des.layers[static_cast<std::size_t>(k)];
            auto measure = [&] { return BladeGen::Profile::measure_physical_thickness(lay.custom, 0.10, 0.90); };
            auto loop_of = [](const BladeGen::Profile::ProfileParams& p) { return BladeGen::Profile::Profile2D(p).sample_loop().xy; };
            int changes = 0;
            const auto counter = QObject::connect(panel, &Designer::ParameterPanel::designChanged, [&changes] { ++changes; });
            auto type_enter = [&](QDoubleSpinBox* sb, double value) {  // type the value and press Enter
                auto* le = sb->findChild<QLineEdit*>();
                le->selectAll();
                le->setText(QString::number(value, 'f', 6));
                QKeyEvent ev(QEvent::KeyPress, Qt::Key_Return, Qt::NoModifier);
                QApplication::sendEvent(sb, &ev);
                QApplication::processEvents();
            };
            auto wait = [](int ms) {
                QElapsedTimer t;
                t.start();
                while (t.elapsed() < ms) QApplication::processEvents(QEventLoop::AllEvents, 20);
            };
            auto focus = [&](QWidget* x) {
                w.activateWindow();
                w.raise();
                QApplication::processEvents();
                x->setFocus(Qt::OtherFocusReason);
                QApplication::processEvents();
                return x->hasFocus();
            };
            auto settle = [&] {
                w.submit();
                w.settle();
            };
            const auto m0 = measure();
            const auto th0 = lay.custom.thickness;
            if (std::abs(f_t->value() - m0.t_max) > 1e-6 || std::abs(f_x->value() - m0.x_max) > 1e-5 || !f_le->isReadOnly() ||
                psmode->currentIndex() != 0 || !f_d2->isReadOnly() ||
                std::abs(f_d2->value() - BladeGen::Profile::ps_offsets(lay.custom)[1]) > 1e-6) {
                std::fprintf(stderr, "self-test: the PS & Thickness tab does not show the layer (t_max %g vs %g, mode %d)\n", f_t->value(), m0.t_max,
                             psmode->currentIndex());
                return 25;
            }
            // 0. the LE / TE circles of the Profile Section view are the construction's edge geometry:
            //    centre p_mid, radius b, every plotted point at distance b, P_SS and P_PS on the circle
            {
                v->layer = k;
                v->setContent(Designer::Content::ProfileSection);
                QApplication::processEvents();
                const BladeGen::Profile::Profile2D pe(lay.custom);
                const auto& sec = *w.session().result->layers[static_cast<std::size_t>(k)].section;
                int found = 0;
                for (const auto& s : v->plotWidget()->series()) {
                    const bool le = s.name.startsWith("LE circle"), te = s.name.startsWith("TE circle");
                    if (!le && !te) continue;
                    ++found;
                    const auto& g = le ? pe.le_geometry() : pe.te_geometry();
                    const auto& gs = le ? sec.control->le_edge : sec.control->te_edge;
                    double worst = 0.0;
                    for (const auto& q : s.pts) worst = std::max(worst, std::abs(std::hypot(q.x() - g.p_mid.x(), q.y() - g.p_mid.y()) - g.b));
                    const double on_ss = std::abs((g.p_ss - g.p_mid).norm() - g.b), on_ps = std::abs((g.p_ps - g.p_mid).norm() - g.b);
                    if (gs.p_mid != g.p_mid || gs.b != g.b || g.b != (le ? lay.custom.le.radius : lay.custom.te.radius) || s.pts.size() < 20 ||
                        worst > 1e-12 || on_ss > 1e-12 || on_ps > 1e-12) {
                        std::fprintf(stderr, "self-test: the %s circle is not the edge geometry (radius error %g, P_SS %g, P_PS %g)\n", le ? "LE" : "TE",
                                     worst, on_ss, on_ps);
                        return 50;
                    }
                }
                if (found != 2) {
                    std::fprintf(stderr, "self-test: %d edge circles in the Profile Section view (2 expected)\n", found);
                    return 51;
                }
            }
            // 1. Thickness Law: Enter on a focused t_max: one solve, the library's message kept
            const bool focused = focus(f_t);
            BladeGen::Profile::PhysicalThickness t1 = m0;
            t1.t_max = 0.095;
            t1.x_max = std::round(m0.x_max * 1e5) / 1e5;  // what the position field holds
            const auto expect = BladeGen::Profile::solve_physical_thickness(lay.custom, t1);
            const int solves0 = panel->physicalSolves(), changes0 = changes;
            type_enter(f_t, 0.095);
            const auto m1 = measure();
            const auto th1 = lay.custom.thickness;
            if (th1.t_max == th0.t_max || std::abs(m1.t_max - 0.095) > 1e-6 || std::abs(m1.x_max - m0.x_max) > 1e-4 ||
                std::abs(f_t->value() - m1.t_max) > 1e-6 || !status->text().contains(QString::fromStdString(expect.message)) ||
                panel->physicalSolves() != solves0 + 1 || changes != changes0 + 1) {
                std::fprintf(stderr,
                             "self-test: the physical edit t_max = 0.095 (field %s) did not solve exactly once with the library's result "
                             "(%d solves, %d changes; t_max %g; status %s; expected %s)\n",
                             focused ? "focused" : "NOT focused", panel->physicalSolves() - solves0, changes - changes0, m1.t_max,
                             qPrintable(status->text()), expect.message.c_str());
                return 26;
            }
            settle();
            // 2. two arrow steps on the position: one solve after the debounce
            const double x_target = std::round((f_x->value() + 2.0 * f_x->singleStep()) * 1e5) / 1e5;
            const int solves1 = panel->physicalSolves();
            for (int i = 0; i < 2; ++i) {
                QKeyEvent ev(QEvent::KeyPress, Qt::Key_Up, Qt::NoModifier);
                QApplication::sendEvent(f_x, &ev);
                QApplication::processEvents();
            }
            if (lay.custom.thickness.mprime_max != th1.mprime_max) {
                std::fprintf(stderr, "self-test: an arrow step solved prev its debounce\n");
                return 27;
            }
            wait(900);
            const auto m2 = measure();
            if (std::abs(m2.x_max - x_target) > 1e-4 || std::abs(m2.t_max - 0.095) > 1e-6 || panel->physicalSolves() != solves1 + 1) {
                std::fprintf(stderr, "self-test: the arrow steps did not solve once to x/c %g (got %g, %d solves; %s)\n", x_target, m2.x_max,
                             panel->physicalSolves() - solves1, qPrintable(status->text()));
                return 28;
            }
            settle();
            // 3. a refused edit keeps the parameters and its message, one attempt
            const auto before_refusal = BladeGen::Profile::to_vector(lay.custom);
            (void)focus(f_t);
            const int solves2 = panel->physicalSolves(), changes2 = changes;
            type_enter(f_t, 0.5);
            if (BladeGen::Profile::to_vector(lay.custom) != before_refusal || !status->text().contains("refused") ||
                std::abs(f_t->value() - m2.t_max) > 1e-6 || panel->physicalSolves() != solves2 + 1 || changes != changes2) {
                std::fprintf(stderr, "self-test: the unreachable edit t_max = 0.5 changed the profile, ran %d times or was not reported (%s)\n",
                             panel->physicalSolves() - solves2, qPrintable(status->text()));
                return 29;
            }
            // 4. a focused, unedited t_max during a drag follows it; its focus-out does not solve
            (void)focus(f_t);
            const auto th_drag = lay.custom.thickness;
            const int solves3 = panel->physicalSolves(), changes3 = changes;
            v->layer = k;
            v->setContent(Designer::Content::ProfileSection);
            v->simulateDrag(Designer::ContentView::kSsHandle + 2, QPointF(lay.custom.ss.ctrl2_mprime + 0.01, lay.custom.ss.ctrl2_theta));
            settle();
            const auto md = measure();
            f_t->clearFocus();
            QApplication::processEvents();
            if (lay.custom.thickness.t_max != th_drag.t_max || lay.custom.thickness.mprime_max != th_drag.mprime_max ||
                lay.custom.thickness.t_le != th_drag.t_le || lay.custom.thickness.t_te != th_drag.t_te ||
                panel->physicalSolves() != solves3 || changes != changes3) {
                std::fprintf(stderr, "self-test: a drag with a focused physical field changed the thickness parameters or solved (%d solves)\n",
                             panel->physicalSolves() - solves3);
                return 30;
            }
            if (std::abs(f_t->value() - md.t_max) > 1e-6) {
                std::fprintf(stderr, "self-test: the physical fields did not follow the drag (%g vs %g)\n", f_t->value(), md.t_max);
                return 31;
            }
            // 5. an arrow step and a layer switch inside the debounce: no solve, on either layer
            {
                QPushButton* other = nullptr;
                QPushButton* back = nullptr;
                const int ko = k > 0 ? k - 1 : k + 1;
                for (auto* b : w.findChildren<QPushButton*>()) {
                    if (b->isCheckable() && b->text() == QString::fromStdString(des.layers[static_cast<std::size_t>(ko)].name)) other = b;
                    if (b->isCheckable() && b->text() == QString::fromStdString(lay.name)) back = b;
                }
                if (!other || !back) {
                    std::fprintf(stderr, "self-test: the layer buttons were not found\n");
                    return 34;
                }
                const auto here = BladeGen::Profile::to_vector(lay.custom);
                const auto there = BladeGen::Profile::to_vector(des.layers[static_cast<std::size_t>(ko)].custom);
                const int solves4 = panel->physicalSolves();
                QKeyEvent ev(QEvent::KeyPress, Qt::Key_Up, Qt::NoModifier);
                QApplication::sendEvent(f_x, &ev);
                QApplication::processEvents();
                other->click();
                wait(900);
                if (panel->physicalSolves() != solves4 || BladeGen::Profile::to_vector(lay.custom) != here ||
                    BladeGen::Profile::to_vector(des.layers[static_cast<std::size_t>(ko)].custom) != there) {
                    std::fprintf(stderr, "self-test: a layer switch inside the debounce solved (%d solves)\n", panel->physicalSolves() - solves4);
                    return 35;
                }
                back->click();
                QApplication::processEvents();
                settle();
            }
            // 6. Thickness Law -> Direct Offsets through the selector: the same geometry, no solve
            const auto loop_law = loop_of(lay.custom);
            const auto law_d = BladeGen::Profile::ps_offsets(lay.custom);
            const int solves5 = panel->physicalSolves();
            psmode->setCurrentIndex(1);
            QApplication::processEvents();
            settle();
            if (lay.custom.ps.mode != PsMode::DirectOffsets || loop_of(lay.custom) != loop_law || lay.custom.ps.offsets != law_d ||
                f_d2->isReadOnly() || std::abs(f_d2->value() - law_d[1]) > 1e-6 || panel->physicalSolves() != solves5) {
                std::fprintf(stderr, "self-test: Law -> Direct Offsets changed the geometry or solved\n");
                return 36;
            }
            // 7. Direct Offsets: a physical edit changes only the offsets, once
            {
                const auto prev = lay.custom;
                (void)focus(f_t);
                const int s0 = panel->physicalSolves();
                type_enter(f_t, 0.092);
                const auto m = measure();
                if (panel->physicalSolves() != s0 + 1 || std::abs(m.t_max - 0.092) > 1e-6 || lay.custom.ps.mprime_ctrl != prev.ps.mprime_ctrl ||
                    BladeGen::Profile::to_vector(lay.custom) != BladeGen::Profile::to_vector(prev) || lay.custom.ps.offsets == prev.ps.offsets ||
                    lay.custom.ps.mode != PsMode::DirectOffsets) {
                    std::fprintf(stderr, "self-test: the direct-offset physical edit did not change only the offsets (t_max %g; %s)\n", m.t_max,
                                 qPrintable(status->text()));
                    return 37;
                }
                settle();
            }
            // 8. an offset edit keeps its station and the other points; no solve
            {
                const auto prev = lay.custom;
                const BladeGen::Profile::Profile2D pb(prev);
                const int s0 = panel->physicalSolves();
                (void)focus(f_d2);
                type_enter(f_d2, prev.ps.offsets[1] + 0.002);
                const BladeGen::Profile::Profile2D pa(lay.custom);
                if (std::abs(lay.custom.ps.offsets[1] - (prev.ps.offsets[1] + 0.002)) > 5e-7 /* the field rounds to 1e-6 */ || lay.custom.ps.mprime_ctrl != prev.ps.mprime_ctrl ||
                    pa.ps_free_points()[0] != pb.ps_free_points()[0] || pa.ps_free_points()[2] != pb.ps_free_points()[2] ||
                    panel->physicalSolves() != s0) {
                    std::fprintf(stderr, "self-test: the offset edit moved its station or another point, or solved\n");
                    return 38;
                }
                f_d2->clearFocus();
                settle();
            }
            // 9. a station edit: a bad one is refused, a good one keeps the offset
            {
                Designer::Knob* st2 = nullptr;
                for (auto* kn : w.findChildren<Designer::Knob*>())
                    for (auto* lab : kn->findChildren<QLabel*>())
                        if (lab->text() == "point 2") st2 = kn;
                if (!st2) {
                    std::fprintf(stderr, "self-test: the station knob of point 2 was not found\n");
                    return 39;
                }
                auto* sb = st2->findChild<QDoubleSpinBox*>();
                const auto prev = lay.custom;
                sb->setValue(prev.ps.mprime_ctrl[0] + 0.001);  // closer than the minimum spacing to point 1
                QApplication::processEvents();
                if (lay.custom.ps.mprime_ctrl != prev.ps.mprime_ctrl || !ps_status->text().contains("refused") ||
                    std::abs(sb->value() - prev.ps.mprime_ctrl[1]) > 1e-4) {
                    std::fprintf(stderr, "self-test: a station that breaks the spacing was not refused (%s)\n", qPrintable(ps_status->text()));
                    return 40;
                }
                sb->setValue(0.5);
                QApplication::processEvents();
                if (std::abs(lay.custom.ps.mprime_ctrl[1] - 0.5) > 1e-9 || lay.custom.ps.offsets != prev.ps.offsets) {
                    std::fprintf(stderr, "self-test: a station edit changed an offset\n");
                    return 41;
                }
                settle();
            }
            // 10. 2-D drag of free point 2: station and offset from the SS foot point; no solve
            {
                const auto prev = lay.custom;
                const BladeGen::Profile::Profile2D pb(prev);
                const double u = pb.ss_u_at_mprime(0.47);
                const auto D = pb.suction_side().derivs(u, 1);
                const BladeGen::Math::Vec2 nrm = BladeGen::Math::right_normal(BladeGen::Math::unit<2>(D[1]));
                const BladeGen::Math::Vec2 P = D[0] + 0.07 * nrm;
                const int s0 = panel->physicalSolves();
                v->layer = k;
                v->setContent(Designer::Content::ProfileSection);
                v->simulateDrag(Designer::ContentView::kPsHandle + 3, QPointF(P.x(), P.y()));
                const BladeGen::Profile::Profile2D pa(lay.custom);
                if (std::abs(lay.custom.ps.mprime_ctrl[1] - D[0].x()) > 1e-9 || std::abs(lay.custom.ps.offsets[1] - 0.07) > 1e-9 ||
                    lay.custom.ps.offsets[0] != prev.ps.offsets[0] || lay.custom.ps.offsets[2] != prev.ps.offsets[2] ||
                    pa.ps_free_points()[0] != pb.ps_free_points()[0] || pa.ps_free_points()[2] != pb.ps_free_points()[2] ||
                    (pa.ps_free_points()[1] - P).norm() > 1e-9 || panel->physicalSolves() != s0) {
                    std::fprintf(stderr, "self-test: the 2-D drag of a free PS point did not give its station and offset (m' %g, d %g)\n",
                                 lay.custom.ps.mprime_ctrl[1], lay.custom.ps.offsets[1]);
                    return 42;
                }
                settle();
                const auto valid = lay.custom;
                v->simulateDrag(Designer::ContentView::kPsHandle + 3, QPointF(-0.3, 0.0));  // ahead of the LE: refused
                {  // a point whose foot point is 0.002 behind point 1's station: closer than the spacing allows
                    const BladeGen::Profile::Profile2D pv(valid);
                    const auto Dc = pv.suction_side().derivs(pv.ss_u_at_mprime(valid.ps.mprime_ctrl[0] + 0.002), 1);
                    const BladeGen::Math::Vec2 Pc = Dc[0] + 0.05 * BladeGen::Math::right_normal(BladeGen::Math::unit<2>(Dc[1]));
                    v->simulateDrag(Designer::ContentView::kPsHandle + 3, QPointF(Pc.x(), Pc.y()));
                }
                if (BladeGen::Profile::to_vector(lay.custom) != BladeGen::Profile::to_vector(valid) || lay.custom.ps.offsets != valid.ps.offsets ||
                    lay.custom.ps.mprime_ctrl != valid.ps.mprime_ctrl) {
                    std::fprintf(stderr, "self-test: an invalid 2-D drag changed the profile\n");
                    return 43;
                }
                settle();
            }
            // 10b. a drag whose intermediate move is accepted and whose release is refused: the
            //      geometry keeps the last accepted state and the station knobs show it; the reason is shown
            {
                Designer::Knob* st2 = nullptr;
                for (auto* kn : w.findChildren<Designer::Knob*>())
                    for (auto* lab : kn->findChildren<QLabel*>())
                        if (lab->text() == "point 2") st2 = kn;
                const BladeGen::Profile::Profile2D pb(lay.custom);
                const auto Dm = pb.suction_side().derivs(pb.ss_u_at_mprime(0.52), 1);
                const BladeGen::Math::Vec2 Pm = Dm[0] + 0.06 * BladeGen::Math::right_normal(BladeGen::Math::unit<2>(Dm[1]));
                v->simulateDragMove(Designer::ContentView::kPsHandle + 3, QPointF(Pm.x(), Pm.y()), false);  // accepted
                v->simulateDragMove(Designer::ContentView::kPsHandle + 3, QPointF(-0.3, 0.0), true);        // release: refused
                QApplication::processEvents();
                if (!st2 || std::abs(lay.custom.ps.mprime_ctrl[1] - Dm[0].x()) > 1e-9 || std::abs(st2->value() - lay.custom.ps.mprime_ctrl[1]) > 1e-4 ||
                    !ps_status->text().contains("drag refused")) {
                    std::fprintf(stderr, "self-test: after a refused drag release the knobs do not show the geometry (knob %g, station %g; %s)\n",
                                 st2 ? st2->value() : -1.0, lay.custom.ps.mprime_ctrl[1], qPrintable(ps_status->text()));
                    return 46;
                }
                settle();
            }
            // 10c. a negative offset typed into the field: refused, the field restored
            {
                const auto prev = lay.custom;
                (void)focus(f_d2);
                type_enter(f_d2, -0.01);
                if (lay.custom.ps.offsets != prev.ps.offsets || !ps_status->text().contains("refused") ||
                    std::abs(f_d2->value() - prev.ps.offsets[1]) > 1e-6) {
                    std::fprintf(stderr, "self-test: a negative offset was not refused (%g; %s)\n", lay.custom.ps.offsets[1], qPrintable(ps_status->text()));
                    return 47;
                }
                f_d2->clearFocus();
                settle();
            }
            // 10d. a drag of a free PS point across the SS: refused, the profile unchanged
            {
                const auto prev = lay.custom;
                const BladeGen::Profile::Profile2D pb(prev);
                const auto Dx = pb.suction_side().derivs(pb.ss_u_at_mprime(prev.ps.mprime_ctrl[1]), 1);
                const BladeGen::Math::Vec2 Px = Dx[0] - 0.02 * BladeGen::Math::right_normal(BladeGen::Math::unit<2>(Dx[1]));
                v->simulateDrag(Designer::ContentView::kPsHandle + 3, QPointF(Px.x(), Px.y()));
                QApplication::processEvents();
                if (lay.custom.ps.offsets != prev.ps.offsets || lay.custom.ps.mprime_ctrl != prev.ps.mprime_ctrl || !ps_status->text().contains("drag refused")) {
                    std::fprintf(stderr, "self-test: a drag across the SS was not refused (d %g; %s)\n", lay.custom.ps.offsets[1], qPrintable(ps_status->text()));
                    return 48;
                }
                settle();
            }
            // the thickness and section views in Direct Offsets mode (no law curve; the offsets as markers)
            v->layer = k;
            for (const auto view : {Designer::Content::ThicknessCurrent, Designer::Content::ProfileSection}) {
                v->setContent(view);
                QApplication::processEvents();
                const QImage img = v->image();
                if (img.isNull() || img.width() < 10) {
                    std::fprintf(stderr, "self-test: empty %s image in Direct Offsets mode\n", qPrintable(Designer::contentName(view)));
                    return 45;
                }
                img.save(dir + (view == Designer::Content::ThicknessCurrent ? "/thickness_direct_offsets.png" : "/section_direct_offsets.png"));
            }
            // 11. back to the law by fitting it to the offsets (the selector asks; the panel call does not)
            {
                const auto d_before = lay.custom.ps.offsets;
                // the selector's dialog path, answered by the test hook: cancel keeps Direct Offsets ...
                panel->setPsModeDialogAnswer(2);
                psmode->setCurrentIndex(0);
                QApplication::processEvents();
                if (lay.custom.ps.mode != PsMode::DirectOffsets || psmode->currentIndex() != 1) {
                    panel->setPsModeDialogAnswer(-1);
                    std::fprintf(stderr, "self-test: cancelling the Offsets -> Law dialog changed the mode\n");
                    return 49;
                }
                // ... and "fit the law" returns to the law
                panel->setPsModeDialogAnswer(0);
                psmode->setCurrentIndex(0);
                QApplication::processEvents();
                panel->setPsModeDialogAnswer(-1);
                settle();
                const auto d_after = BladeGen::Profile::ps_offsets(lay.custom);
                double dev = 0.0;
                for (std::size_t i = 0; i < 3; ++i) dev = std::max(dev, std::abs(d_after[i] - d_before[i]));
                if (lay.custom.ps.mode != PsMode::ThicknessLaw || psmode->currentIndex() != 0 || dev > 1e-9) {
                    std::fprintf(stderr, "self-test: the law refit did not reproduce the offsets (deviation %g; %s)\n", dev, qPrintable(ps_status->text()));
                    return 44;
                }
            }
            // 12. the raw knobs show negative raw values (solver results) as they are
            lay.custom.thickness.t_le = -0.0099;
            lay.custom.thickness.t_te = -0.0006;
            panel->sync();
            QApplication::processEvents();
            int knobs = 0;
            for (auto* lab : w.findChildren<QLabel*>()) {
                if (!lab->toolTip().startsWith("thickness.")) continue;
                auto* kn = qobject_cast<Designer::Knob*>(lab->parentWidget());
                if (!kn) continue;
                ++knobs;
                const double raw = BladeGen::Profile::get_param(lay.custom, lab->toolTip().toStdString());
                if (!kn->isEnabled() || std::abs(kn->value() - raw) > 1e-4) {
                    std::fprintf(stderr, "self-test: raw law knob %s %s (%g vs %g)\n", qPrintable(lab->toolTip()), kn->isEnabled() ? "wrong" : "disabled",
                                 kn->value(), raw);
                    return 32;
                }
            }
            if (knobs < 6) {
                std::fprintf(stderr, "self-test: %d raw law knobs found\n", knobs);
                return 33;
            }
            QObject::disconnect(counter);
            std::printf("self-test: PS & Thickness: law physical edits (focused Enter, debounce, refusal, stale focus, layer switch), "
                        "Law -> Offsets, offset physical edit, offset / station edits, 2-D drag, law refit OK%s\n",
                        focused ? "" : " (focus not available: unfocused)");
            des.layers[static_cast<std::size_t>(k)] = saved;
            panel->sync();
            v->setContent(Designer::Content::BladeToBlade);
            settle();
        }
        // the PS & Thickness tab of the layer page (the default design's active layer)
        for (auto* tw : w.findChildren<QTabWidget*>())
            for (int i = 0; i < tw->count(); ++i)
                if (tw->tabText(i) == "PS && Thickness") {
                    tw->setCurrentIndex(i);
                    QApplication::processEvents();
                    if (auto* box = tw->parentWidget()) box->grab().save(dir + "/panel_ps_thickness.png");
                }
        if (auto* box = w.findChild<QToolBox*>()) {  // the meridional page (re-stagger inputs)
            const int page = box->currentIndex();
            box->setCurrentIndex(0);
            QApplication::processEvents();
            box->grab().save(dir + "/panel_meridional.png");
            box->setCurrentIndex(page);
        }
        w.grab().save(dir + "/window.png");
        std::printf("self-test: %d view renders OK, geometry %.1f ms\n", n, 1000.0 * w.session().result->seconds);
        return 0;
    }
    if (cli.isSet(shot)) {
        w.settle();
        QApplication::processEvents();
        const bool ok = w.grab().save(cli.value(shot));
        return ok ? 0 : 6;
    }
    return QApplication::exec();
}
