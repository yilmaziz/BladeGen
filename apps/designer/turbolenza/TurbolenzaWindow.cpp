// The TURBOlenza window: tree, pages, the solve on a worker thread, post-processing windows,
// saving, and the offscreen self-test (see TurbolenzaWindow.hpp).
#include "TurbolenzaWindow.hpp"

#include "ParameterPanel.hpp"
#include "PlotWidget.hpp"

#include "turbolenza/RunFileBladeGen.hpp"

#include <QApplication>
#include <QCheckBox>
#include <QCloseEvent>
#include <QComboBox>
#include <QDateTime>
#include <QDir>
#include <QDoubleSpinBox>
#include <QElapsedTimer>
#include <QFile>
#include <QFileDialog>
#include <QFileInfo>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QLineEdit>
#include <QMenuBar>
#include <QMessageBox>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QSpinBox>
#include <QSplitter>
#include <QTableWidget>
#include <QStackedWidget>
#include <QStatusBar>
#include <QTimer>
#include <QTreeWidget>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <iostream>
#include <limits>
#include <numbers>
#include <vector>

namespace Designer {

using namespace BladeGen;
namespace T = BladeGen::Turbolenza;

namespace {

enum Page : int { kBlade = 0, kCascade, kMesh, kSolver, kRun, kPost, kStudy };
constexpr double kDeg = 180.0 / std::numbers::pi;
const QStringList kExportNames = {"surface_mach.csv", "surface_pressure.csv", "convergence_history.csv", "fields.csv", "run_summary.json",
                                  "bl_suction.csv", "bl_pressure.csv", "bl_history.csv", "case.json", "solution.json"};

}  // namespace

// ── worker thread -> GUI ─────────────────────────────────────────────────────

struct TurbolenzaWindow::Channel
{
    std::mutex mu;
    std::vector<T::PassRecord> records;  ///< not yet taken by the GUI
    std::vector<std::string> lines;
    std::atomic<bool> cancel{false};
    std::atomic<bool> done{false};
    std::optional<T::Case> c;
    std::optional<T::RunResult> result;
    std::string error;  ///< build_case failed
};

struct TurbolenzaWindow::StudyChannel
{
    std::mutex mu;
    std::vector<std::string> lines;
    std::vector<std::pair<std::string, T::PassRecord>> records;  ///< (level, pass), not yet taken by the GUI
    std::vector<T::MeshStudyEntry> finished;                    ///< levels done, not yet taken
    std::atomic<bool> cancel{false};
    std::atomic<bool> done{false};
    std::optional<T::MeshStudyResult> result;
    std::string error;  ///< the study itself failed
};

/// The run's observer (v1 monitor.ConsoleProgress + the GUI channel): every line goes to the
/// program's terminal at once (flushed) and to the window's log; observation only.
class TurbolenzaWindow::Observer : public T::RunObserver
{
public:
    explicit Observer(Channel& ch) : ch_(ch) {}
    void say(const std::string& line)
    {
        std::cout << line << std::endl;
        std::lock_guard<std::mutex> g(ch_.mu);
        ch_.lines.push_back(line);
    }
    void start(const T::SolveInfo& i) override
    {
        auto tol = [](double v) {
            char b[32];
            std::snprintf(b, sizeof b, "%.1e", v);
            return std::string(b);
        };
        char b[512];
        const std::string bl = i.bl_iteration ? "[BL iteration " + std::to_string(*i.bl_iteration) + "] " : std::string();
        std::snprintf(b, sizeof b, "%s%s solve: %d x %d nodes, at most %d passes; tolerances rho %s, W %s, Kutta %s; mdot' %.6g (%s); "
                      "first beta2 %.4f deg; %d thread(s), %s",
                      bl.c_str(), i.mode.c_str(), i.n_m, i.n_eta, i.max_passes, tol(i.density_tolerance).c_str(), tol(i.velocity_tolerance).c_str(),
                      i.kutta_tolerance ? tol(*i.kutta_tolerance).c_str() : "-", i.mass_flow_per_depth, i.mass_flow_source.c_str(),
                      i.exit_angle_start * kDeg, i.threads, i.linear_solver.c_str());
        say(b);
    }
    void update(const T::PassRecord& r) override
    {
        const std::string line = T::format_record(r);
        std::cout << line << std::endl;
        std::lock_guard<std::mutex> g(ch_.mu);
        ch_.lines.push_back(line);
        ch_.records.push_back(r);
    }
    void finish(bool converged, const std::string& error) override { say(converged ? std::string("converged") : "stopped: " + error); }

private:
    Channel& ch_;
};

/// A post-processing window (top level); onClose runs when the user closes it.
class TurbolenzaWindow::PostWindow : public QWidget
{
public:
    PostWindow(const QString& title, QWidget* parent) : QWidget(parent, Qt::Window)
    {
        setWindowTitle(title);
        box = new QVBoxLayout(this);
        resize(1000, 680);
    }
    QVBoxLayout* box = nullptr;
    std::function<void()> onClose;

protected:
    void closeEvent(QCloseEvent* e) override
    {
        if (onClose) onClose();
        e->accept();
    }
};

// ── window ───────────────────────────────────────────────────────────────────

TurbolenzaWindow::TurbolenzaWindow(Session& s, QWidget* parent) : QMainWindow(parent, Qt::Window), s_(s)
{
    setWindowTitle("TURBOlenza");
    resize(1500, 950);
    auto* split = new QSplitter(Qt::Horizontal, this);
    tree_ = new QTreeWidget(split);
    tree_->setHeaderHidden(true);
    tree_->setMinimumWidth(190);
    stack_ = new QStackedWidget(split);
    stack_->addWidget(bladePage());
    stack_->addWidget(cascadePage());
    stack_->addWidget(meshPage());
    stack_->addWidget(solverPage());
    stack_->addWidget(runPage());
    stack_->addWidget(postPage());
    stack_->addWidget(studyPage());
    split->addWidget(tree_);
    split->addWidget(stack_);
    split->setStretchFactor(1, 1);
    split->setSizes({220, 1280});
    setCentralWidget(split);
    status_ = new QLabel(this);
    statusBar()->addWidget(status_, 1);
    buildTree();
    buildMenus();
    poll_ = new QTimer(this);
    poll_->setInterval(100);
    connect(poll_, &QTimer::timeout, this, [this] {
        pollRun();
        pollStudy();
    });
    takeDunavantPreset();
    showPage(kBlade);
}

TurbolenzaWindow::~TurbolenzaWindow()
{
    if (mesh_watch_) mesh_watch_->waitForFinished();
    if (ch_) ch_->cancel = true;
    if (sch_) sch_->cancel = true;
    if (worker_.joinable()) worker_.join();
    if (study_worker_.joinable()) study_worker_.join();
}

void TurbolenzaWindow::closeEvent(QCloseEvent* e)
{
    if (running() || studyRunning()) {
        const auto b = QMessageBox::question(this, "TURBOlenza", "A solve is running. Stop it and close?");
        if (b != QMessageBox::Yes) {
            e->ignore();
            return;
        }
        stopRun();
        stopStudy();
        if (worker_.joinable()) worker_.join();  // the solver stops after its current pass
        if (study_worker_.joinable()) study_worker_.join();
        pollRun();
        pollStudy();
    }
    for (auto* w : {res_win_, contour_win_, loading_win_, bl_win_, study_beta_win_, study_load_win_})
        if (w) w->hide();
    e->accept();
}

void TurbolenzaWindow::buildTree()
{
    auto* pre = new QTreeWidgetItem(tree_, {"Pre-processing"});
    auto add = [&](QTreeWidgetItem* parent, const QString& name, int page, int which) {
        auto* it = parent ? new QTreeWidgetItem(parent, {name}) : new QTreeWidgetItem(tree_, {name});
        it->setData(0, Qt::UserRole, page);
        it->setData(0, Qt::UserRole + 1, which);
        items_.push_back(it);
        return it;
    };
    pre->setData(0, Qt::UserRole, kBlade);
    add(pre, "Blade", kBlade, 0);
    add(pre, "Cascade", kCascade, 0);
    add(pre, "Mesh", kMesh, 0);
    auto* solver = add(pre, "Solver", kSolver, 0);
    add(solver, "Mesh independence", kStudy, 0);
    add(nullptr, "Run", kRun, 0);
    auto* post = add(nullptr, "Post-processing", kPost, 0);
    add(post, "Residuals", kPost, 1);
    add(post, "Contours", kPost, 2);
    add(post, "Blade loading", kPost, 3);
    add(post, "Boundary layer", kPost, 6);
    add(post, "Mesh study: beta_out", kPost, 4);
    add(post, "Mesh study: blade loading", kPost, 5);
    tree_->expandAll();
    connect(tree_, &QTreeWidget::itemClicked, this, [this](QTreeWidgetItem* it, int) {
        showPage(it->data(0, Qt::UserRole).toInt());
        const int which = it->data(0, Qt::UserRole + 1).toInt();
        if (which == 1) showResiduals();
        else if (which == 2) showContours();
        else if (which == 3) showLoading();
        else if (which == 4) showStudyBetaOut();
        else if (which == 5) showStudyLoading();
        else if (which == 6) showBoundaryLayer();
    });
}

void TurbolenzaWindow::buildMenus()
{
    auto* file = menuBar()->addMenu("&File");
    file->addAction("&Save results...", this, [this] { saveDialog(); });
    file->addAction("&Load run...", this, [this] { loadDialog(); });  // not in v1: a saved run folder
    file->addAction("Save &mesh study...", this, [this] { saveStudyDialog(); });
    file->addSeparator();
    file->addAction("&Close", this, [this] { close(); });
    auto* run = menuBar()->addMenu("&Run");
    run->addAction("&Generate mesh", this, [this] {
        showPage(kMesh);
        generateMesh();
    });
    run->addAction("&Run", this, [this] { startRun(); });
    run->addAction("&Stop", this, [this] { stopRun(); });
    auto* post = menuBar()->addMenu("&Post-processing");
    post->addAction("&Residuals", this, [this] { showResiduals(); });
    post->addAction("&Contours", this, [this] { showContours(); });
    post->addAction("&Blade loading", this, [this] { showLoading(); });
    post->addAction("Boundary &layer", this, [this] { showBoundaryLayer(); });
    post->addAction("Mesh study: &beta_out", this, [this] { showStudyBetaOut(); });
    post->addAction("Mesh study: blade &loading", this, [this] { showStudyLoading(); });
}

void TurbolenzaWindow::showPage(int index)
{
    stack_->setCurrentIndex(index);
    for (auto* it : items_)
        if (it->data(0, Qt::UserRole).toInt() == index && it->data(0, Qt::UserRole + 1).toInt() == 0) {
            tree_->blockSignals(true);
            tree_->setCurrentItem(it);
            tree_->blockSignals(false);
        }
    if (index == kCascade) refreshCascade();
}

void TurbolenzaWindow::takeLayer(int k)
{
    if (k < 0 || k >= static_cast<int>(s_.design.layers.size())) return;
    source_layer_ = k;
    layer_ = s_.design.layers[static_cast<std::size_t>(k)];  // a copy: the 3-D design is not touched
    syncing_ = true;
    layer_combo_->setCurrentIndex(k);
    syncing_ = false;
    layerTaken();
    status_->setText(QString("blade: a copy of layer %1 of the design").arg(QString::fromStdString(layer_.name)));
}

void TurbolenzaWindow::takeDunavantPreset()
{
    layer_ = Design::dunavant_naca65_12a10_layer();
    // the combo (and the design layer whose stream surface the 3-D options use) is the design's "Mid"
    int k = layer_combo_->findText(QString::fromStdString(layer_.name));
    if (k < 0) k = std::min(2, layer_combo_->count() - 1);
    if (k >= 0) source_layer_ = k;
    syncing_ = true;
    layer_combo_->setCurrentIndex(k);
    syncing_ = false;
    layerTaken();
    status_->setText("blade: the Dunavant (1955) NACA 65-(12A10)10 section (emery_base fit, TE radius 0.0015 c)");
}

void TurbolenzaWindow::layerTaken()
{
    syncBlade();
    setCascadeDefaults(layer_.stagger_deg, layer_.solidity);
    section_.reset();
    section_error_.clear();
    stream_.reset();
    stream_error_.clear();
    cascade_.reset();
    mesh_case_.reset();
    refreshProfile();
    schedulePreview();
}

const T::BladeSection* TurbolenzaWindow::section()
{
    if (!section_ && section_error_.isEmpty()) {
        QApplication::setOverrideCursor(Qt::WaitCursor);
        try {
            section_ = T::section_from_layer(layer_, ev_, &fit_);
        } catch (const std::exception& e) {
            section_error_ = e.what();
        }
        QApplication::restoreOverrideCursor();
        refreshProfile();
    }
    return section_ ? &*section_ : nullptr;
}

// ── run ──────────────────────────────────────────────────────────────────────

void TurbolenzaWindow::startRun()
{
    if (running() || studyRunning()) return;
    QString input_error;
    const auto input = caseInput(input_error);
    if (!input) {
        run_status_->setText(input_error);
        showPage(kRun);
        return;
    }
    run_settings_ = settings();
    run_record_ = runRecord(run_settings_, *input);  // not in v1: case.json of this run (the layer copy at its start)
    no_solution_note_.clear();
    records_.clear();
    result_.reset();
    run_case_.reset();
    redrawContours();  // the open post-processing windows drop the previous run's readout
    redrawLoading();
    log_->clear();
    if (res_win_ && res_win_->isVisible()) res_win_->close();  // the plot comes back to the Run page
    ch_ = std::make_unique<Channel>();
    const double tk = run_settings_.solver_mode == T::SolverMode::CoupledKutta ? run_settings_.kutta_tolerance
                                                                               : std::numeric_limits<double>::quiet_NaN();
    Tl::drawResiduals(residuals_, {}, run_settings_.density_tolerance, run_settings_.velocity_tolerance.value_or(run_settings_.density_tolerance), tk,
                      "running");
    worker_ = std::thread([ch = ch_.get(), st = run_settings_, in = *input] {
        Observer obs(*ch);
        try {
            T::Case c = in.stream ? T::build_case(st, *in.stream) : T::build_case(st, in.section);
            obs.say(T::format_case_summary(c));
            obs.say(T::format_grid_summary(c));
            {
                std::lock_guard<std::mutex> g(ch->mu);
                ch->c = c;
            }
            T::RunResult r = T::run_case(c, &obs, &ch->cancel);
            obs.say(T::format_run_report(r));
            std::lock_guard<std::mutex> g(ch->mu);
            ch->result = std::move(r);
        } catch (const std::exception& e) {
            obs.say(std::string("the case cannot be run: ") + e.what());
            std::lock_guard<std::mutex> g(ch->mu);
            ch->error = e.what();
        }
        ch->done = true;
    });
    updateRunButtons();
    run_status_->setText(QString("running: %1, %2 thread(s)").arg(QString::fromStdString(run_settings_.case_name)).arg(run_settings_.threads));
    status_->setText("solving...");
    last_plot_ms_ = 0;
    poll_->start();
    showPage(kRun);
}

void TurbolenzaWindow::stopRun()
{
    if (ch_ && running()) {
        ch_->cancel = true;
        run_status_->setText("stopping after the current pass...");
    }
}

void TurbolenzaWindow::pollRun()
{
    if (!ch_) return;
    std::vector<std::string> lines;
    std::vector<T::PassRecord> recs;
    {
        std::lock_guard<std::mutex> g(ch_->mu);
        lines.swap(ch_->lines);
        recs.swap(ch_->records);
    }
    if (!lines.empty()) {
        QString t;
        for (const auto& l : lines) t += QString::fromStdString(l).trimmed() + "\n";
        t.chop(1);
        log_->appendPlainText(t);
    }
    records_.insert(records_.end(), recs.begin(), recs.end());
    const qint64 now = QDateTime::currentMSecsSinceEpoch();
    if (!recs.empty() && now - last_plot_ms_ >= 300) {  // at most ~3 redraws a second
        last_plot_ms_ = now;
        updateLivePlot(false);
    }
    if (ch_->done && worker_.joinable()) {
        worker_.join();
        runFinished();
    }
}

void TurbolenzaWindow::updateLivePlot(bool final)
{
    const auto& st = run_settings_;
    const double tk = st.solver_mode == T::SolverMode::CoupledKutta ? st.kutta_tolerance : std::numeric_limits<double>::quiet_NaN();
    QString status = QString("%1 passes").arg(records_.size());
    if (final && result_)
        status = result_->converged ? QString("converged in %1 passes").arg(result_->iterations)
                                    : QString("NOT CONVERGED after %1 passes: %2").arg(result_->iterations).arg(QString::fromStdString(result_->error));
    Tl::drawResiduals(residuals_, records_, st.density_tolerance, st.velocity_tolerance.value_or(st.density_tolerance), tk, status);
    if (final && result_) residuals_->setBadge({status, result_->converged ? 0 : 1});
}

void TurbolenzaWindow::runFinished()
{
    poll_->stop();
    pollRun();  // the last lines
    {
        std::lock_guard<std::mutex> g(ch_->mu);
        if (ch_->c) run_case_ = std::move(ch_->c);
        if (ch_->result) result_ = std::move(ch_->result);
        if (!ch_->error.empty()) run_status_->setText("the case cannot be run: " + QString::fromStdString(ch_->error));
    }
    updateRunButtons();
    if (!result_) {
        status_->setText("the case cannot be run");
        updateLivePlot(true);
        return;
    }
    const auto& r = *result_;
    run_status_->setText(r.converged ? QString("converged in %1 passes, %2 s").arg(r.iterations).arg(r.runtime.wall_time_s, 0, 'f', 2)
                                     : QString("NOT CONVERGED after %1 passes: %2").arg(r.iterations).arg(QString::fromStdString(r.error)));
    status_->setText(run_status_->text());
    report_->setText(QString::fromStdString(T::format_run_report(r)));
    updateLivePlot(true);  // the one history, drawn once more with its final status
    if (r.solution) openPostWindows();
}

void TurbolenzaWindow::updateRunButtons()
{
    const bool run = running(), study = studyRunning();
    for (auto* b : {run_, run2_, study_run_}) b->setEnabled(!run && !study);
    stop_->setEnabled(run);
    stop2_->setEnabled(run);
    study_stop_->setEnabled(study);
    study_save_->setEnabled(!study && study_ && !study_->levels.empty());
}

// ── mesh study ───────────────────────────────────────────────────────────────

void TurbolenzaWindow::startStudy()
{
    if (running() || studyRunning()) return;
    std::vector<std::string> levels;
    const bool hgrid_study = study_family_ && study_family_->currentIndex() == 1;  // not in v1: the H-grid levels
    if (hgrid_study) {
        levels = T::hgrid_study_levels(study_hlevels_->value());
    } else {
        for (std::size_t k = 0; k < study_check_.size() && k < T::kGridLevels.size(); ++k)
            if (study_check_[k]->isChecked()) levels.emplace_back(T::kGridLevels[k]);
    }
    showPage(kStudy);
    if (levels.empty()) {
        study_status_->setText("check at least one grid level");
        return;
    }
    QString input_error;
    const auto input = caseInput(input_error);
    if (!input) {
        study_status_->setText(input_error);
        return;
    }
    study_settings_ = settings();
    study_settings_.grid_family = hgrid_study ? T::GridFamily::EnigmaHGrid : T::GridFamily::Aungier;
    study_ = T::MeshStudyResult{};
    study_records_.clear();
    study_level_.clear();
    study_table_->setRowCount(0);
    log_->clear();
    sch_ = std::make_unique<StudyChannel>();
    redrawStudyResiduals("running");
    study_worker_ = std::thread([ch = sch_.get(), st = study_settings_, in = *input, levels] {
        auto say = [ch](const std::string& line) {
            std::cout << line << std::endl;
            std::lock_guard<std::mutex> g(ch->mu);
            ch->lines.push_back(line);
        };
        const int n = static_cast<int>(levels.size());
        T::MeshStudyCallbacks cb;
        cb.level_started = [&](const std::string& level, int k, int n_m, int n_eta) {
            char t[256];
            std::snprintf(t, sizeof t, "[%s] mesh study level %d of %d: %d x %d nodes", level.c_str(), k + 1, n, n_m, n_eta);
            say(t);
        };
        cb.pass = [&](const std::string& level, const T::PassRecord& r) {
            const std::string line = "[" + level + "] " + T::format_record(r);
            std::cout << line << std::endl;
            std::lock_guard<std::mutex> g(ch->mu);
            ch->lines.push_back(line);
            ch->records.emplace_back(level, r);
        };
        cb.level_finished = [&](const T::MeshStudyEntry& e) {
            char t[1024];
            if (e.converged)
                std::snprintf(t, sizeof t, "[%s] converged in %d passes: beta_out %.4f deg, max Mach %.4f, %.2f s", e.level.c_str(), e.passes,
                              e.beta_out_deg, e.mach_max, e.wall_time_s);
            else
                std::snprintf(t, sizeof t, "[%s] NOT CONVERGED after %d passes (%.2f s): %s", e.level.c_str(), e.passes, e.wall_time_s,
                              e.error.c_str());
            say(t);
            std::lock_guard<std::mutex> g(ch->mu);
            ch->finished.push_back(e);
        };
        try {
            T::MeshStudyResult r =
                T::run_mesh_study(st, in.section, levels, cb, &ch->cancel, in.stream ? &*in.stream : nullptr);
            say(r.cancelled ? "mesh study stopped: the remaining levels were skipped" : "mesh study finished");
            std::lock_guard<std::mutex> g(ch->mu);
            ch->result = std::move(r);
        } catch (const std::exception& e) {
            say(std::string("the mesh study failed: ") + e.what());
            std::lock_guard<std::mutex> g(ch->mu);
            ch->error = e.what();
        }
        ch->done = true;
    });
    updateRunButtons();
    study_status_->setText(QString("mesh study running: %1 level(s), %2 thread(s)").arg(levels.size()).arg(study_settings_.threads));
    status_->setText("mesh study running...");
    study_plot_ms_ = 0;
    poll_->start();
}

void TurbolenzaWindow::stopStudy()
{
    if (sch_ && studyRunning()) {
        sch_->cancel = true;
        study_status_->setText("stopping after the current pass...");
    }
}

void TurbolenzaWindow::pollStudy()
{
    if (!sch_) return;
    std::vector<std::string> lines;
    std::vector<std::pair<std::string, T::PassRecord>> recs;
    std::vector<T::MeshStudyEntry> done;
    {
        std::lock_guard<std::mutex> g(sch_->mu);
        lines.swap(sch_->lines);
        recs.swap(sch_->records);
        done.swap(sch_->finished);
    }
    if (!lines.empty()) {
        QString t;
        for (const auto& l : lines) t += QString::fromStdString(l).trimmed() + "\n";
        t.chop(1);
        log_->appendPlainText(t);
    }
    for (auto& [level, r] : recs) {
        if (level != study_level_) {  // a new level: its own live history
            study_level_ = level;
            study_records_.clear();
        }
        study_records_.push_back(r);
    }
    const qint64 now = QDateTime::currentMSecsSinceEpoch();
    if (!recs.empty() && now - study_plot_ms_ >= 300) {  // at most ~3 redraws a second
        study_plot_ms_ = now;
        redrawStudyResiduals(QString("[%1] %2 passes").arg(QString::fromStdString(study_level_)).arg(study_records_.size()));
    }
    for (auto& e : done) {
        addStudyRow(e);
        if (study_) study_->levels.push_back(std::move(e));
    }
    if (sch_->done && study_worker_.joinable()) {
        study_worker_.join();
        studyFinished();
    }
}

void TurbolenzaWindow::studyFinished()
{
    poll_->stop();
    pollStudy();  // the last lines and levels
    std::string error;
    {
        std::lock_guard<std::mutex> g(sch_->mu);
        if (sch_->result) study_ = std::move(sch_->result);  // the same levels, in the order run
        error = sch_->error;
    }
    updateRunButtons();
    int converged = 0;
    const int n = study_ ? static_cast<int>(study_->levels.size()) : 0;
    if (study_)
        for (const auto& e : study_->levels) converged += e.converged ? 1 : 0;
    if (!error.empty())
        study_status_->setText("the mesh study failed: " + QString::fromStdString(error));
    else
        study_status_->setText(QString("mesh study %1: %2 of %3 level(s) converged")
                                   .arg(study_ && study_->cancelled ? "stopped" : "finished")
                                   .arg(converged)
                                   .arg(n));
    status_->setText(study_status_->text());
    redrawStudyResiduals(QString("[%1] %2 passes").arg(QString::fromStdString(study_level_)).arg(study_records_.size()));
    if (n > 0) {
        showStudyBetaOut();
        showStudyLoading();
    }
}

void TurbolenzaWindow::addStudyRow(const T::MeshStudyEntry& e)
{
    const int row = study_table_->rowCount();
    study_table_->insertRow(row);
    auto f = [](double v, int d) { return std::isfinite(v) ? QString::number(v, 'f', d) : QString("-"); };
    auto cell = [&](int col, const QString& t) {
        auto* it = new QTableWidgetItem(t);
        study_table_->setItem(row, col, it);
        return it;
    };
    cell(0, QString::fromStdString(e.level));
    cell(1, e.n_m > 0 ? QString("%1 x %2").arg(e.n_m).arg(e.n_eta) : QString("-"));
    cell(2, f(e.dm_over_chord, 5));
    cell(3, QString::number(e.passes));
    auto* st = cell(4, e.converged ? QString("converged") : QString::fromStdString(e.error));
    if (!e.converged) {
        st->setForeground(QColor(200, 0, 0));
        st->setToolTip(QString::fromStdString(e.error));
    }
    cell(5, f(e.beta_out_deg, 4));
    cell(6, f(e.mach_max, 4));
    cell(7, f(e.wall_time_s, 2));
}

void TurbolenzaWindow::redrawStudyResiduals(const QString& status)
{
    const auto& st = study_settings_;
    const double tk = st.solver_mode == T::SolverMode::CoupledKutta ? st.kutta_tolerance : std::numeric_limits<double>::quiet_NaN();
    Tl::drawResiduals(study_residuals_, study_records_, st.density_tolerance, st.velocity_tolerance.value_or(st.density_tolerance), tk, status);
}

void TurbolenzaWindow::showStudyBetaOut()
{
    if (!study_beta_win_) {
        study_beta_win_ = new PostWindow("TURBOlenza: Mesh study, beta_out", this);
        auto* row = new QHBoxLayout;
        study_x_ = new QComboBox(study_beta_win_);
        study_x_->addItems({"dm / c", "total nodes"});
        row->addWidget(new QLabel("x axis", study_beta_win_));
        row->addWidget(study_x_);
        row->addStretch(1);
        study_beta_win_->box->addLayout(row);
        study_beta_plot_ = new PlotWidget(study_beta_win_);
        study_beta_win_->box->addWidget(study_beta_plot_, 1);
        connect(study_x_, &QComboBox::currentIndexChanged, this, [this] { redrawStudyBetaOut(); });
    }
    redrawStudyBetaOut();
    study_beta_win_->show();
    study_beta_win_->raise();
}

void TurbolenzaWindow::redrawStudyBetaOut()
{
    if (!study_beta_plot_) return;
    if (!study_ || study_->levels.empty()) {
        study_beta_plot_->setBadge({"no mesh study yet", 1});
        study_beta_plot_->update();
        return;
    }
    Tl::drawStudyBetaOut(study_beta_plot_, study_->levels, study_x_->currentIndex() == 1);
}

void TurbolenzaWindow::showStudyLoading()
{
    if (!study_load_win_) {
        study_load_win_ = new PostWindow("TURBOlenza: Mesh study, blade loading", this);
        auto* row = new QHBoxLayout;
        study_q_ = new QComboBox(study_load_win_);
        study_q_->addItems({"Mach number", "static pressure p", "Dunavant S = (Pt1 - p) / q1"});
        row->addWidget(new QLabel("quantity", study_load_win_));
        row->addWidget(study_q_);
        row->addStretch(1);
        study_load_win_->box->addLayout(row);
        study_load_plot_ = new PlotWidget(study_load_win_);
        study_load_win_->box->addWidget(study_load_plot_, 1);
        connect(study_q_, &QComboBox::currentIndexChanged, this, [this] { redrawStudyLoading(); });
    }
    redrawStudyLoading();
    study_load_win_->show();
    study_load_win_->raise();
}

void TurbolenzaWindow::redrawStudyLoading()
{
    if (!study_load_plot_) return;
    if (!study_ || study_->levels.empty()) {
        study_load_plot_->setBadge({"no mesh study yet", 1});
        study_load_plot_->update();
        return;
    }
    const int q = study_q_->currentIndex();
    Tl::drawStudyLoading(study_load_plot_, study_->levels,
                         q == 0 ? Tl::LoadingQuantity::Mach : q == 1 ? Tl::LoadingQuantity::Pressure : Tl::LoadingQuantity::DunavantS);
}

QStringList TurbolenzaWindow::saveStudy(const QString& dir, bool overwrite)
{
    QStringList out;
    if (!study_ || study_->levels.empty()) throw std::runtime_error("no mesh study to save");
    // write_mesh_study returns the files it wrote, relative to dir
    for (const auto& f : T::write_mesh_study(*study_, dir.toStdString(), overwrite)) out << QDir(dir).filePath(QString::fromStdString(f));
    showStudyBetaOut();
    showStudyLoading();
    auto png = [&](PlotWidget* w, const QString& name) {
        const QString path = QDir(dir).filePath(name);
        if (!overwrite && QFileInfo::exists(path)) throw std::runtime_error(("file exists: " + path).toStdString());
        if (!w->image().save(path)) throw std::runtime_error(("cannot write " + path).toStdString());
        out << path;
    };
    QApplication::processEvents();
    const int x0 = study_x_->currentIndex(), q0 = study_q_->currentIndex();
    study_x_->setCurrentIndex(0);
    png(study_beta_plot_, "mesh_study_beta_out.png");
    study_x_->setCurrentIndex(x0);
    const char* names[3] = {"mesh_study_loading_mach.png", "mesh_study_loading_pressure.png", "mesh_study_loading_dunavant_S.png"};
    for (int q = 0; q < 3; ++q) {
        study_q_->setCurrentIndex(q);
        png(study_load_plot_, names[q]);
    }
    study_q_->setCurrentIndex(q0);
    return out;
}

void TurbolenzaWindow::saveStudyDialog()
{
    if (!study_ || study_->levels.empty() || studyRunning()) {
        QMessageBox::information(this, "TURBOlenza", "There is no finished mesh study to save yet.");
        return;
    }
    const QString dir = QFileDialog::getExistingDirectory(this, "Save the TURBOlenza mesh study into");
    if (dir.isEmpty()) return;
    bool exists = QFileInfo::exists(QDir(dir).filePath("mesh_study.csv"));
    for (const auto& e : study_->levels) exists = exists || QFileInfo::exists(QDir(dir).filePath(QString::fromStdString(e.level)));
    bool overwrite = false;
    if (exists) {
        if (QMessageBox::question(this, "TURBOlenza", "The directory already holds a mesh study. Overwrite it?") != QMessageBox::Yes) return;
        overwrite = true;
    }
    try {
        const auto files = saveStudy(dir, overwrite);
        status_->setText(QString("%1 files written to %2").arg(files.size()).arg(dir));
    } catch (const std::exception& e) {
        QMessageBox::warning(this, "TURBOlenza", QString("The mesh study was not saved: %1").arg(e.what()));
    }
}

// ── post-processing ──────────────────────────────────────────────────────────

void TurbolenzaWindow::openPostWindows()
{
    showResiduals();
    showContours();
    showLoading();
    if (result_ && result_->viscous) showBoundaryLayer();
}

void TurbolenzaWindow::showResiduals()
{
    if (!res_win_) {
        res_win_ = new PostWindow("TURBOlenza: Residuals", this);
        res_win_->onClose = [this] {  // the plot goes back to the Run page
            run_plot_note_->hide();
            run_plot_box_->addWidget(residuals_);
            residuals_->show();
        };
    }
    if (residuals_->parentWidget() != res_win_) {
        res_win_->box->addWidget(residuals_);
        run_plot_note_->show();
    }
    res_win_->show();
    res_win_->raise();
}

void TurbolenzaWindow::showContours()
{
    if (!contour_win_) {
        contour_win_ = new PostWindow("TURBOlenza: Contours", this);
        auto* row = new QHBoxLayout;
        contour_field_ = new QComboBox(contour_win_);
        contour_field_->addItems({"static pressure", "relative Mach number"});
        bands_ = new QSpinBox(contour_win_);
        bands_->setRange(4, 48);
        bands_->setValue(16);
        isolines_ = new QCheckBox("iso-lines", contour_win_);
        isolines_->setChecked(true);
        row->addWidget(new QLabel("field", contour_win_));
        row->addWidget(contour_field_);
        row->addWidget(new QLabel("bands", contour_win_));
        row->addWidget(bands_);
        row->addWidget(isolines_);
        contour_bl_ = new QCheckBox("boundary layer (δ*, δ)", contour_win_);
        contour_bl_->setChecked(false);
        contour_bl_->setToolTip("a viscous run: the displacement thickness δ* (solid) and the layer thickness δ (dashed) drawn "
                                "normal to the blade surfaces, and the separation points (x); the wake is not drawn");
        row->addWidget(contour_bl_);
        // not in v1: the drawn solution's own grid over the contours (kept while the field changes and between runs)
        contour_grid_ = new QCheckBox("show grid", contour_win_);
        contour_grid_->setChecked(false);
        contour_grid_->setToolTip("the grid of the drawn solution, thin and semi-transparent, on every passage copy: "
                                  "Aungier's grid at the solution's exit angle; the ENIGMAgrid H-grid rebuilt at its final "
                                  "β_out (not the Mesh page's preview)");
        row->addWidget(contour_grid_);
        row->addStretch(1);
        contour_win_->box->addLayout(row);
        contour_plot_ = new PlotWidget(contour_win_);
        contour_win_->box->addWidget(contour_plot_, 1);
        connect(contour_field_, &QComboBox::currentIndexChanged, this, [this] { redrawContours(); });
        connect(bands_, &QSpinBox::valueChanged, this, [this] { redrawContours(); });
        connect(isolines_, &QCheckBox::toggled, this, [this] { redrawContours(); });
        connect(contour_bl_, &QCheckBox::toggled, this, [this] { redrawContours(); });
        connect(contour_grid_, &QCheckBox::toggled, this, [this] { redrawContours(); });
    }
    redrawContours();
    contour_win_->show();
    contour_win_->raise();
}

void TurbolenzaWindow::redrawContours()
{
    if (!contour_plot_) return;
    if (!result_ || !result_->solution) {
        contour_plot_->setBadge({no_solution_note_.isEmpty() ? QString("no solution yet: run a case") : no_solution_note_, 1});
        contour_plot_->setInfo({});  // no readout without the solution it belongs to
        contour_plot_->update();
        return;
    }
    const bool mach = contour_field_->currentIndex() == 1;
    const auto& r = *result_;
    const QString title = QString("%1: β_out %2°%3")
                              .arg(mach ? "Relative Mach number" : "Static pressure [Pa]")
                              .arg(r.solution->exit_angle * kDeg, 0, 'f', 3)
                              .arg(r.converged ? "" : "  [NOT CONVERGED]");
    contour_bl_->setEnabled(r.viscous.has_value());
    // the readout and the stagnation markers come from the same RunResult as the drawn solution (never cached)
    Tl::drawContours(contour_plot_, *r.solution, mach ? Tl::ContourField::Mach : Tl::ContourField::Pressure, bands_->value(),
                     isolines_->isChecked(), title, r.viscous && contour_bl_->isChecked() ? &*r.viscous : nullptr,
                     r.summary ? &*r.summary : nullptr, contour_grid_->isChecked());
    contour_plot_->setBadge({});
}

void TurbolenzaWindow::showLoading()
{
    if (!loading_win_) {
        loading_win_ = new PostWindow("TURBOlenza: Blade loading", this);
        auto* row = new QHBoxLayout;
        loading_q_ = new QComboBox(loading_win_);
        loading_q_->addItems({"Mach number", "static pressure p", "Dunavant S = (Pt1 - p) / q1"});
        row->addWidget(new QLabel("quantity", loading_win_));
        row->addWidget(loading_q_);
        row->addStretch(1);
        loading_win_->box->addLayout(row);
        loading_inviscid_ = new QCheckBox("also the inviscid loading (BL iteration 0)", loading_win_);
        loading_inviscid_->setChecked(true);
        loading_inviscid_->setToolTip("a viscous run: the reported loading is the coupled one; this adds the inviscid "
                                      "solution's (dashed)");
        row->insertWidget(row->count() - 1, loading_inviscid_);
        loading_dunavant_ = new QCheckBox("Dunavant (1955), measured", loading_win_);
        loading_dunavant_->setChecked(false);
        loading_dunavant_->setToolTip("the measured loading of the Dunavant cascade, NACA 65-(12A10)10 (Mach number and "
                                      "S only; tests/turbolenza/validation/dunavant1955)");
        row->insertWidget(row->count() - 1, loading_dunavant_);
        loading_fig56_ = new QCheckBox("Aungier Fig. 5-6 (M_in 0.65)", loading_win_);
        loading_fig56_->setToolTip("Aungier (2003) Fig. 5-6: his potential-flow solution and predicted separation point, "
                                   "digitized (Mach number only; tests/turbolenza/validation/aungier2003_fig5_6_5_7)");
        loading_fig57_ = new QCheckBox("Aungier Fig. 5-7 (M_in 0.757)", loading_win_);
        loading_fig57_->setToolTip("Aungier (2003) Fig. 5-7: his transonic potential-flow solution at M_in 0.757, digitized "
                                   "(Mach number only)");
        row->insertWidget(row->count() - 1, loading_fig56_);
        row->insertWidget(row->count() - 1, loading_fig57_);
        loading_plot_ = new PlotWidget(loading_win_);
        loading_win_->box->addWidget(loading_plot_, 1);
        connect(loading_q_, &QComboBox::currentIndexChanged, this, [this] { redrawLoading(); });
        connect(loading_inviscid_, &QCheckBox::toggled, this, [this] { redrawLoading(); });
        connect(loading_dunavant_, &QCheckBox::toggled, this, [this] { redrawLoading(); });
        connect(loading_fig56_, &QCheckBox::toggled, this, [this] { redrawLoading(); });
        connect(loading_fig57_, &QCheckBox::toggled, this, [this] { redrawLoading(); });
    }
    redrawLoading();
    loading_win_->show();
    loading_win_->raise();
}

void TurbolenzaWindow::redrawLoading()
{
    if (!loading_plot_) return;
    if (!result_ || !result_->solution) {
        loading_plot_->setBadge({no_solution_note_.isEmpty() ? QString("no solution yet: run a case") : no_solution_note_, 1});
        loading_plot_->update();
        return;
    }
    const int q = loading_q_->currentIndex();
    const auto& r = *result_;
    const QString what = q == 0 ? "Blade-surface Mach number" : q == 1 ? "Blade-surface static pressure" : "Blade-surface pressure coefficient";
    const bool coupled = r.viscous && r.viscous->coupling == "two_way";
    loading_inviscid_->setEnabled(coupled);
    QString title = QString("%1: β_out %2°%3").arg(what).arg(r.solution->exit_angle * kDeg, 0, 'f', 3).arg(r.converged ? "" : "  [NOT CONVERGED]");
    if (coupled) title += QString("  (coupled; inviscid β_out %1°)").arg(r.viscous->inviscid_exit_angle * kDeg, 0, 'f', 3);
    Tl::LoadingOverlays ov;
    ov.inviscid = coupled && loading_inviscid_->isChecked() ? &*r.viscous : nullptr;
    ov.layers = r.viscous ? &*r.viscous : nullptr;
    ov.dunavant1955 = loading_dunavant_->isChecked();
    ov.aungier_fig5_6 = loading_fig56_->isChecked();
    ov.aungier_fig5_7 = loading_fig57_->isChecked();
    ov.summary = r.summary ? &*r.summary : nullptr;
    Tl::drawLoading(loading_plot_, *r.solution, q == 0 ? Tl::LoadingQuantity::Mach : q == 1 ? Tl::LoadingQuantity::Pressure : Tl::LoadingQuantity::DunavantS,
                    title, ov);
    loading_dunavant_->setEnabled(q != 1);
    loading_fig56_->setEnabled(q == 0);
    loading_fig57_->setEnabled(q == 0);
    loading_plot_->setBadge({});
}

bool TurbolenzaWindow::referenceCase() const
{
    const T::CaseSettings& st = run_case_ ? run_case_->settings : run_settings_;
    return std::abs(st.inlet_flow_angle_deg - 45.0) < 0.05 && st.inlet_mach && std::abs(*st.inlet_mach - 0.65) < 0.005 &&
           std::abs(st.solidity - 1.0) < 0.005 && std::abs(st.stagger_deg - 33.0) < 0.05;
}

void TurbolenzaWindow::showBoundaryLayer()
{
    if (!bl_win_) {
        bl_win_ = new PostWindow("TURBOlenza: Boundary layer (Aungier 2003 Sec. 5.6)", this);
        auto* row = new QHBoxLayout;
        bl_q_ = new QComboBox(bl_win_);
        bl_q_->addItems({"shape factor H", "θ / c", "δ* / c", "skin friction c_f", "Re_θ"});
        bl_x_ = new QComboBox(bl_win_);
        bl_x_->addItems({"x / c", "station fraction f"});
        bl_x_->setToolTip("x / c: the chordwise position of each wall node; f = (m − m_first) / (m_last − m_first): the "
                          "blade-station fraction, the abscissa of Aungier's Figs. 5-6 and 5-15 as we read them");
        bl_overlay_ = new QCheckBox("Aungier 2003 Fig. 5-15 (H)", bl_win_);
        bl_overlay_->setToolTip("the digitized H of Aungier's Fig. 5-15 (NACA 65(12A10)-10, β1 45°, M1 0.65), shown by "
                                "default for that case; its abscissa is the station fraction f (compare on f)");
        row->addWidget(new QLabel("quantity", bl_win_));
        row->addWidget(bl_q_);
        row->addWidget(new QLabel("abscissa", bl_win_));
        row->addWidget(bl_x_);
        row->addWidget(bl_overlay_);
        row->addStretch(1);
        bl_win_->box->addLayout(row);
        auto* split = new QSplitter(Qt::Vertical, bl_win_);
        bl_plot_ = new PlotWidget(split);
        auto* hist = new QSplitter(Qt::Horizontal, split);
        bl_change_plot_ = new PlotWidget(hist);
        bl_beta_plot_ = new PlotWidget(hist);
        split->addWidget(bl_plot_);
        split->addWidget(hist);
        split->setStretchFactor(0, 3);
        split->setStretchFactor(1, 2);
        bl_win_->box->addWidget(split, 1);
        connect(bl_q_, &QComboBox::currentIndexChanged, this, [this] { redrawBoundaryLayer(); });
        connect(bl_x_, &QComboBox::currentIndexChanged, this, [this] { redrawBoundaryLayer(); });
        connect(bl_overlay_, &QCheckBox::toggled, this, [this] { redrawBoundaryLayer(); });
    }
    bl_overlay_->blockSignals(true);
    bl_overlay_->setChecked(referenceCase());
    bl_overlay_->blockSignals(false);
    redrawBoundaryLayer();
    bl_win_->show();
    bl_win_->raise();
}

void TurbolenzaWindow::redrawBoundaryLayer()
{
    if (!bl_plot_) return;
    if (!result_ || !result_->viscous) {
        for (auto* w : {bl_plot_, bl_change_plot_, bl_beta_plot_}) {
            w->setBadge({no_solution_note_.isEmpty() ? QString("no boundary layer: run a case with the boundary layer on (Solver page)")
                                                     : no_solution_note_,
                         1});
            w->update();
        }
        return;
    }
    const auto& r = *result_;
    const auto& v = *r.viscous;
    const int q = bl_q_->currentIndex();
    const T::BlIteration* last = v.history.empty() ? nullptr : &v.history.back();
    const bool on_f = bl_x_->currentIndex() == 1;
    auto xc = [](double x) { return std::isfinite(x) ? QString::number(x, 'f', 3) : QString("none"); };
    // history.back() is the iteration whose layers are shown (layers_iteration): the values match the curves;
    // on f, the shown layers' own station fractions
    const double nan = std::nan("");
    const double tr_ss = on_f ? v.suction.transition_f : (last ? last->transition_x_c_ss : nan);
    const double tr_ps = on_f ? v.pressure_side.transition_f : (last ? last->transition_x_c_ps : nan);
    const double sp_ss = on_f ? v.suction.separation_f : (last ? last->separation_x_c_ss : nan);
    const double sp_ps = on_f ? v.pressure_side.separation_f : (last ? last->separation_x_c_ps : nan);
    QString title = QString("Boundary layer, %1 (%2, %3), BL iteration %10: transition SS %4 / PS %5, separation SS %6 / PS %7 "
                            "(%11), loss ω %8%9")
                        .arg(QString::fromStdString(v.coupling))
                        .arg(QString::fromStdString(v.laminar_cf_form))
                        .arg(QString::fromStdString(v.wake_model))
                        .arg(xc(tr_ss))
                        .arg(xc(tr_ps))
                        .arg(xc(sp_ss))
                        .arg(xc(sp_ps))
                        .arg(v.loss_omega, 0, 'f', 4)
                        .arg(r.converged ? "" : "  [NOT CONVERGED]")
                        .arg(v.layers_iteration)
                        .arg(on_f ? "f" : "x/c");
    const Tl::BlQuantity which = q == 0   ? Tl::BlQuantity::H
                                 : q == 1 ? Tl::BlQuantity::ThetaOverC
                                 : q == 2 ? Tl::BlQuantity::DeltaStarOverC
                                 : q == 3 ? Tl::BlQuantity::Cf
                                          : Tl::BlQuantity::ReTheta;
    Tl::drawBoundaryLayer(bl_plot_, v, run_case_ ? run_case_->settings.chord : 1.0, which, bl_overlay_->isChecked(), title,
                          on_f ? Tl::BlAbscissa::StationFraction : Tl::BlAbscissa::ChordX);
    Tl::drawBlChange(bl_change_plot_, v, run_case_ ? run_case_->settings.bl_tolerance : std::nan(""));
    Tl::drawBlBetaOut(bl_beta_plot_, v);
}

QStringList TurbolenzaWindow::saveResults(const QString& dir, bool overwrite)
{
    QStringList out;
    if (!result_ || !run_case_) throw std::runtime_error("no run to save");
    // export_run returns the names of the files it wrote, relative to dir
    for (const auto& f : T::export_run(*result_, *run_case_, dir.toStdString(), overwrite))
        out << QDir(dir).filePath(QString::fromStdString(f));
    // not in v1: the complete inputs and solution, what "Load run" reads (RunFile.hpp)
    if (run_record_)
        for (const auto& f : T::export_run_state(*result_, *run_record_, dir.toStdString(), overwrite))
            out << QDir(dir).filePath(QString::fromStdString(f));
    // the plots (each window laid out at its size even when it is hidden)
    showResiduals();
    showContours();
    showLoading();
    auto png = [&](PlotWidget* w, const QString& name) {
        const QString path = QDir(dir).filePath(name);
        if (!overwrite && QFileInfo::exists(path)) throw std::runtime_error(("file exists: " + path).toStdString());
        if (!w->image().save(path)) throw std::runtime_error(("cannot write " + path).toStdString());
        out << path;
    };
    QApplication::processEvents();
    png(residuals_, "residuals.png");
    const int f0 = contour_field_->currentIndex(), q0 = loading_q_->currentIndex();
    contour_field_->setCurrentIndex(0);
    png(contour_plot_, "contour_pressure.png");
    contour_field_->setCurrentIndex(1);
    png(contour_plot_, "contour_mach.png");
    contour_field_->setCurrentIndex(f0);
    const char* names[3] = {"loading_mach.png", "loading_pressure.png", "loading_dunavant_S.png"};
    for (int q = 0; q < 3; ++q) {
        loading_q_->setCurrentIndex(q);
        png(loading_plot_, names[q]);
    }
    loading_q_->setCurrentIndex(q0);
    if (result_->viscous) {
        showBoundaryLayer();
        QApplication::processEvents();
        const int b0 = bl_q_->currentIndex();
        const char* bl_names[5] = {"bl_H.png", "bl_theta.png", "bl_delta_star.png", "bl_cf.png", "bl_re_theta.png"};
        for (int q = 0; q < 5; ++q) {
            bl_q_->setCurrentIndex(q);
            png(bl_plot_, bl_names[q]);
        }
        bl_q_->setCurrentIndex(0);
        const int x0 = bl_x_->currentIndex();
        bl_x_->setCurrentIndex(1);
        png(bl_plot_, "bl_H_f.png");  // H against the blade-station fraction (Fig. 5-15's abscissa)
        bl_x_->setCurrentIndex(x0);
        bl_q_->setCurrentIndex(b0);
        png(bl_change_plot_, "bl_history_change.png");
        png(bl_beta_plot_, "bl_history_beta_out.png");
    }
    return out;
}

void TurbolenzaWindow::saveDialog()
{
    if (!result_ || !run_case_) {
        QMessageBox::information(this, "TURBOlenza", "There is no run to save yet.");
        return;
    }
    const QString dir = QFileDialog::getExistingDirectory(this, "Save the TURBOlenza results into");
    if (dir.isEmpty()) return;
    bool exists = false;
    for (const auto& n : kExportNames) exists = exists || QFileInfo::exists(QDir(dir).filePath(n));
    bool overwrite = false;
    if (exists) {
        if (QMessageBox::question(this, "TURBOlenza", "The directory already holds results. Overwrite them?") != QMessageBox::Yes) return;
        overwrite = true;
    }
    try {
        const auto files = saveResults(dir, overwrite);
        status_->setText(QString("%1 files written to %2").arg(files.size()).arg(dir));
    } catch (const std::exception& e) {
        QMessageBox::warning(this, "TURBOlenza", QString("The results were not saved: %1").arg(e.what()));
    }
}

// ── load a saved run (not in v1) ─────────────────────────────────────────────

namespace {

/// The keys (dotted paths) where two JSON objects differ.
void differences(const nlohmann::json& a, const nlohmann::json& b, const std::string& path, QStringList& out)
{
    if (a.is_object() && b.is_object()) {
        for (auto it = a.begin(); it != a.end(); ++it)
            differences(it.value(), b.contains(it.key()) ? b.at(it.key()) : nlohmann::json(), path.empty() ? it.key() : path + "." + it.key(), out);
        return;
    }
    if (a.dump() != b.dump())
        out << QString("%1 (saved %2, the page gives %3)").arg(QString::fromStdString(path), QString::fromStdString(a.dump()),
                                                              QString::fromStdString(b.dump()));
}

}  // namespace

void TurbolenzaWindow::loadDialog()
{
    if (running() || studyRunning()) {
        QMessageBox::information(this, "TURBOlenza", "A solve is running: stop it before loading a run.");
        return;
    }
    const QString dir = QFileDialog::getExistingDirectory(this, "Load the TURBOlenza run saved in");
    if (dir.isEmpty()) return;
    QString report;
    const bool ok = loadRun(dir, &report);
    if (!ok) QMessageBox::warning(this, "TURBOlenza", "The run was not loaded:\n\n" + report);
    else if (!report.isEmpty()) QMessageBox::information(this, "TURBOlenza", report);
}

bool TurbolenzaWindow::loadRun(const QString& dir, QString* report)
{
    QStringList notes;
    bool ok = false;
    if (running() || studyRunning()) {
        notes << "a solve is running: stop it first";
    } else if (QFileInfo::exists(QDir(dir).filePath(T::kRunCaseFile))) {
        ok = loadSavedRun(dir, notes);
    } else if (QFileInfo::exists(QDir(dir).filePath("run_summary.json"))) {
        ok = loadOlderRun(dir, notes);
    } else {
        notes << QString("%1 holds neither %2 nor run_summary.json: not a TURBOlenza run folder").arg(dir, T::kRunCaseFile);
    }
    for (const QString& n : notes) std::printf("turbolenza load: %s\n", qPrintable(n));
    if (report) *report = notes.join("\n");
    return ok;
}

bool TurbolenzaWindow::loadSavedRun(const QString& dir, QStringList& notes)
{
    // 1. the inputs, strictly; nothing in the window changes when they are refused
    T::RunCaseRecord rec;
    std::optional<T::BladeRecord> blade;
    try {
        rec = T::read_run_case(QDir(dir).filePath(T::kRunCaseFile).toStdString());
        if (!rec.blade.is_null()) blade = T::blade_record_from_json(rec.blade);
    } catch (const std::exception& e) {
        notes << QString("case.json refused: %1").arg(e.what());
        return false;
    }
    const bool layer_mode = rec.settings.stream_surface == T::StreamSurfaceKind::Layer;
    QApplication::setOverrideCursor(Qt::WaitCursor);
    // 2. the blade: the run's BladeGen layer (its section rebuilt below and compared with the saved one)
    if (blade) {
        int k = blade->source_layer;
        const auto& layers = s_.design.layers;
        const bool same = k >= 0 && k < static_cast<int>(layers.size()) && layers[static_cast<std::size_t>(k)].name == blade->source_layer_name;
        if (!same) {
            k = -1;
            for (std::size_t q = 0; q < layers.size(); ++q)
                if (layers[q].name == blade->source_layer_name) k = static_cast<int>(q);
            notes << (k >= 0 ? QString("the design layer \"%1\" is layer %2 of the open design (saved: %3)")
                                   .arg(QString::fromStdString(blade->source_layer_name))
                                   .arg(k)
                                   .arg(blade->source_layer)
                             : QString("the design layer \"%1\" (index %2) is not in the open design: the layer combo keeps %3")
                                   .arg(QString::fromStdString(blade->source_layer_name))
                                   .arg(blade->source_layer)
                                   .arg(layer_combo_->currentText()));
        }
        if (k >= 0) source_layer_ = k;
        layer_ = blade->layer;
        syncing_ = true;
        if (k >= 0) layer_combo_->setCurrentIndex(k);
        syncing_ = false;
        layerTaken();
    } else {
        notes << "the run has no BladeGen layer (its section was given directly): the Blade page keeps the current blade; "
                 "the saved section is used for this run";
    }
    // 3. the pages
    applySettings(rec.settings);
    if (rec.chord_nominal && rec.solidity_nominal) {  // the nominal values the user gave; the factor is the layer's
        chord_->setValue(*rec.chord_nominal);
        solidity_->setValue(*rec.solidity_nominal);
        if (blade) try {
                (void)T::loaded_nominal_chord(rec, layer_, ev_);
            } catch (const std::exception& e) {
                notes << QString("the nominal chord: %1").arg(e.what());
            }
    } else {
        notes << "the run has no nominal chord and solidity: the Cascade page keeps its own";
    }
    // 4. the section the run took: rebuilt from the layer and compared bit for bit, else the saved one
    std::optional<CaseInput> input;
    if (!layer_mode) {
        const T::BladeSection* sec = blade ? section() : nullptr;
        if (!sec || !T::same_section(*sec, rec.section)) {
            if (blade)
                notes << (sec ? QString("the section rebuilt from the saved layer differs from the saved section: the saved "
                                        "section is used (until the blade is edited)")
                              : QString("the saved layer gives no section (%1): the saved section is used").arg(section_error_));
            section_ = rec.section;
            section_error_.clear();
        }
        input = CaseInput{*section_, std::nullopt};
    } else {
        const T::StreamSurfaceBlade* b = streamBlade();
        if (!b) notes << QString("layer mode: the blade cannot be placed on the open design's stream surface: %1").arg(stream_error_);
        else if (!rec.stream || !T::same_stream_blade(*rec.stream, *b))
            notes << "layer mode: the open design places the layer differently from the saved run (another design?): the "
                     "saved solution cannot be checked against it";
        else input = CaseInput{rec.section, *b};
    }
    // 5. the pages give the saved settings exactly (else Run would solve another case)
    {
        QStringList diff;
        differences(T::case_settings_json(rec.settings), T::case_settings_json(settings()), "", diff);
        if (!diff.isEmpty())
            notes << "the pages do not give these saved settings exactly (Run solves the pages' values): " + diff.join("; ");
    }
    // 6. the case of the saved settings and the saved solution on it (no solve)
    std::optional<T::Case> c;
    std::optional<T::RunResult> r;
    if (input) {
        try {
            c = input->stream ? T::build_case(rec.settings, *input->stream) : T::build_case(rec.settings, input->section);
        } catch (const std::exception& e) {
            notes << QString("the saved inputs do not build a case: %1").arg(e.what());
        }
    }
    const QString sol_path = QDir(dir).filePath(T::kRunSolutionFile);
    if (c) {
        if (!QFileInfo::exists(sol_path)) {
            notes << "solution.json is missing: the solution was not saved; press Run";
        } else {
            try {
                r = T::read_run_solution(sol_path.toStdString(), *c);
            } catch (const std::exception& e) {
                notes << QString("the solution was not restored: %1").arg(e.what());
            }
        }
    }
    QApplication::restoreOverrideCursor();
    // 7. the run state and the plots
    run_settings_ = rec.settings;
    run_record_ = rec;
    run_case_ = c;
    result_ = r;
    records_ = r ? r->records : std::vector<T::PassRecord>{};
    no_solution_note_ = r ? QString() : QString("the saved solution was not restored (see the load report): press Run");
    log_->clear();
    log_->appendPlainText(QString("loaded run %1").arg(dir));
    for (const QString& n : notes) log_->appendPlainText("  " + n);
    if (r) {
        report_->setText(QString::fromStdString(T::format_run_report(*r)));
        run_status_->setText(QString("loaded from %1: %2, %3 passes (no solve)").arg(dir, QString::fromStdString(r->status)).arg(r->iterations));
        updateLivePlot(true);
        if (r->solution) openPostWindows();
    } else {
        report_->setText("loaded inputs only: " + no_solution_note_);
        run_status_->setText(QString("loaded the inputs of %1: no solution").arg(dir));
        updateLivePlot(false);
    }
    redrawContours();
    redrawLoading();
    redrawBoundaryLayer();
    status_->setText(run_status_->text());
    if (family_->currentIndex() == 2) schedulePreview();
    else generateMesh();
    notes.prepend(r ? QString("loaded: the inputs and the solution of %1").arg(dir) : QString("loaded: the inputs of %1").arg(dir));
    return true;
}

bool TurbolenzaWindow::loadOlderRun(const QString& dir, QStringList& notes)
{
    T::SummaryInputs in;
    try {
        in = T::read_run_summary_inputs(QDir(dir).filePath("run_summary.json").toStdString());
    } catch (const std::exception& e) {
        notes << QString("run_summary.json refused: %1").arg(e.what());
        return false;
    }
    std::vector<T::PassRecord> history;
    QString history_note;
    const QString hist = QDir(dir).filePath("convergence_history.csv");
    if (QFileInfo::exists(hist)) {
        try {
            history = T::read_convergence_history(hist.toStdString());
        } catch (const std::exception& e) {
            history_note = QString("convergence_history.csv refused: %1").arg(e.what());
        }
    } else {
        history_note = "convergence_history.csv is missing: no residual history";
    }
    applySettings(in.settings, &in.present);
    // the summary's chord and solidity are the solver's: the nominal page values only where the factor is exactly 1
    auto present = [&](const char* k) { return std::find(in.present.begin(), in.present.end(), k) != in.present.end(); };
    if (present("chord") && present("solidity")) {
        double factor = std::numeric_limits<double>::quiet_NaN();
        try {
            factor = nominalChord().factor;
        } catch (const std::exception&) {
        }
        if (in.settings.stream_surface == T::StreamSurfaceKind::Layer) {
            notes << "layer mode: the summary's chord and solidity are the placed blade's; the Cascade page keeps its own";
        } else if (factor == 1.0) {
            chord_->setValue(in.settings.chord);
            solidity_->setValue(in.settings.solidity);
        } else {
            notes << QString("the summary holds the solver's (corrected) chord %1 m and solidity %2, the current blade's factor is "
                             "%3: the nominal values cannot be told apart, the Cascade page keeps its own")
                         .arg(in.settings.chord, 0, 'g', 17)
                         .arg(in.settings.solidity, 0, 'g', 17)
                         .arg(factor, 0, 'g', 17);
        }
    }
    for (const std::string& n : in.notes) notes << QString::fromStdString(n);
    if (!history_note.isEmpty()) notes << history_note;
    notes << "the Blade page keeps the current blade: check it is the run's before pressing Run";
    run_settings_ = settings();
    run_record_.reset();
    run_case_.reset();
    result_.reset();
    records_ = history;
    no_solution_note_ = "solution fields not saved by this version: press Run";
    log_->clear();
    log_->appendPlainText(QString("loaded the inputs of the older run %1 (%2)").arg(dir, QString::fromStdString(in.status)));
    for (const QString& n : notes) log_->appendPlainText("  " + n);
    report_->setText(QString("loaded the inputs of an older run (%1, status %2):\n%3").arg(dir, QString::fromStdString(in.status), notes.join("\n")));
    updateLivePlot(false);
    residuals_->setBadge({QString("%1 passes of the older run %2 (its history only): %3").arg(history.size()).arg(dir, no_solution_note_), 1});
    residuals_->update();
    redrawContours();
    redrawLoading();
    redrawBoundaryLayer();
    run_status_->setText(QString("loaded the inputs of %1: %2").arg(dir, no_solution_note_));
    status_->setText(run_status_->text());
    if (family_->currentIndex() == 2) schedulePreview();
    else generateMesh();
    notes.prepend(QString("loaded the inputs of the older run %1: %2 inputs restored").arg(dir).arg(in.present.size()));
    return true;
}
// ── self-test ────────────────────────────────────────────────────────────────

const char* TurbolenzaWindow::readoutMismatch()
{
    // the contour plot's readout and the markers are those of the current result (redrawn from it now)
    if (!result_ || !result_->summary) return "the run has no summary for the indicator readout";
    showContours();
    showLoading();
    QApplication::processEvents();
    const T::RunSummary& s = *result_->summary;
    const QVector<InfoLine> want = Tl::indicatorReadout(s);
    const QVector<InfoLine>& have = contour_plot_->info();
    if (have.size() != want.size()) return "the contour readout does not have the summary's lines";
    for (int k = 0; k < have.size(); ++k)
        if (have[k].text != want[k].text || have[k].color != want[k].color) return "the contour readout is not the summary's";
    if (s.diffusion && !have[0].text.contains(QString::number(s.diffusion->D_eq, 'f', 3)))
        return "the contour readout does not show D_eq of this run";
    auto has = [](const PlotWidget* w, const QString& name) {
        for (const auto& x : w->series())
            if (x.name.startsWith(name) && !x.pts.isEmpty()) return true;
        return false;
    };
    if (s.stagnation && (!has(contour_plot_, Tl::kStagnationLegend) || !has(loading_plot_, Tl::kStagnationLegend)))
        return "the stagnation point is not marked on the contours and the loading";
    if (s.rear && !has(contour_plot_, Tl::kRearLegend)) return "the Kutta station is not marked on the contours";
    std::printf("turbolenza self-test: readout %s | %s\n", qPrintable(have[0].text),
                have.size() > 4 ? qPrintable(have[4].text) : "");
    return nullptr;
}

int TurbolenzaWindow::selfTest(const QString& dir, int passes)
{
    QDir().mkpath(dir);
    auto fail = [](const char* what, int code) {
        std::fprintf(stderr, "turbolenza self-test: %s\n", what);
        return code;
    };
    show();
    QApplication::processEvents();
    auto wait_run = [this](int code, const char* what) -> int {
        QElapsedTimer t;
        t.start();
        while (running() || (ch_ && !ch_->done)) {
            QApplication::processEvents(QEventLoop::AllEvents, 50);
            if (t.elapsed() > 600000) {
                stopRun();
                std::fprintf(stderr, "turbolenza self-test: %s took more than 10 minutes\n", what);
                return code;
            }
        }
        QApplication::processEvents();
        return 0;
    };
    auto settle_mesh = [this] {
        QElapsedTimer t;
        t.start();
        while ((previewBusy() || !gen_button_->isEnabled()) && t.elapsed() < 120000) QApplication::processEvents(QEventLoop::AllEvents, 20);
    };
    // the result without the clock (wall / CPU / start time): what a second solve of the same case must reproduce
    auto without_clock = [](const T::RunResult& r) {
        nlohmann::json j = T::run_result_json(r);
        std::function<void(nlohmann::json&)> strip = [&](nlohmann::json& x) {
            if (x.is_object()) {
                for (const char* k : {"runtime", "started", "wall_time_s", "fixed_exit_wall_time_s", "kutta_wall_time_s"})
                    if (x.contains(k)) x[k] = nullptr;
                for (auto it = x.begin(); it != x.end(); ++it) strip(it.value());
            } else if (x.is_array()) {
                for (auto& y : x) strip(y);
            }
        };
        strip(j);
        return j.dump();
    };
    // not in v1: "show grid" on the contours is the drawn solution's own grid, every passage copy, under the markers
    auto grid_overlay = [this]() -> const char* {
        showContours();
        contour_grid_->setChecked(true);
        QApplication::processEvents();
        if (!result_ || !result_->solution) return "no solution for the grid overlay";
        const T::Grid& g = result_->solution->grid;
        const auto& series = contour_plot_->series();
        int at = -1, marker = -1;
        for (int k = 0; k < series.size(); ++k) {
            if (series[k].name == Tl::kGridLegend) at = k;
            if (series[k].name == Tl::kStagnationLegend || series[k].name == Tl::kRearLegend) marker = marker < 0 ? k : marker;
        }
        if (at < 0) return "the contour plot has no grid overlay with show grid on";
        if (marker >= 0 && marker < at) return "the grid overlay is drawn over the stagnation / Kutta markers";
        const int nm = g.n_m(), ne = g.n_eta(), per = nm * (ne + 1) + ne * (nm + 1);
        const auto& pts = series[at].pts;
        if (pts.size() != 3 * per) return "the grid overlay is not every station and eta line of the 3 passage copies";
        const double pitch = g.boundaries.periodic_translation.y;
        for (int k = -1; k <= 1; ++k)
            for (int i = 0; i < nm; ++i)
                for (int j = 0; j < ne; ++j) {
                    const QPointF& p = pts[(k + 1) * per + i * (ne + 1) + j];
                    if (p.x() != g.node_m(i, j) || p.y() != g.node_y(i, j) + k * pitch) return "the grid overlay is not the solution's grid";
                }
        const int f0 = contour_field_->currentIndex();
        contour_field_->setCurrentIndex(1 - f0);
        bool kept = false;
        for (const auto& s : contour_plot_->series()) kept = kept || s.name == Tl::kGridLegend;
        contour_field_->setCurrentIndex(f0);
        if (!contour_grid_->isChecked() || !kept) return "the grid overlay did not stay on when the field changed";
        std::printf("turbolenza self-test: show grid: %d x %d nodes x 3 copies, the solution's grid at beta_out %.4f deg\n", nm, ne,
                    result_->solution->exit_angle * kDeg);
        return nullptr;
    };
    // not in v1: load what was just saved, the solution and the pages exactly the run's
    // pages changed before a load (the load must set them back): a solver, a cascade, an H-grid and a BL control
    auto perturb = [this] {
        case_name_->setText("changed before the load");
        beta1_->setValue(beta1_->value() + 1.0);
        max_rho_->setValue(max_rho_->value() + 1);
        tol_k_->setText("0.001");
        hg_kx_->setValue(hg_kx_->value() - 0.01);
        bl_omega_->setValue(bl_omega_->value() * 0.5);
    };
    auto reload = [&](const QString& from, int code) -> int {
        const std::string saved = T::run_result_json(*result_).dump();
        const std::string saved_settings = T::case_settings_json(run_settings_).dump();
        perturb();
        QString rep;
        if (!loadRun(from, &rep)) return fail(("the saved run was not loaded: " + rep.toStdString()).c_str(), code);
        settle_mesh();
        if (!result_ || T::run_result_json(*result_).dump() != saved) return fail("the loaded solution is not the saved one", code);
        if (T::case_settings_json(settings()).dump() != saved_settings) return fail("the pages after the load do not give the run's settings", code);
        if (const char* why = readoutMismatch()) return fail(why, code);
        std::printf("turbolenza self-test: reloaded %s: %s\n", qPrintable(from), qPrintable(QString(rep).replace('\n', " | ")));
        return 0;
    };    // 0. the window opens on the Dunavant NACA 65-(12A10)10 preset, the combo on "Mid"
    {
        const auto preset = Design::dunavant_naca65_12a10_layer();
        if (layer_.name != preset.name || layer_.method != preset.method || !layer_.fitted_to
            || Profile::to_vector(layer_.custom) != Profile::to_vector(preset.custom) || layer_combo_->currentText() != "Mid")
            return fail("the window did not open on the Dunavant preset", 20);
    }
    // 1. the Mid layer of the open design, copied
    takeLayer(2);
    if (layer_.name != s_.design.layers[2].name) return fail("the Mid layer was not taken", 21);
    const auto* sec = section();
    if (!sec) return fail(("the Mid layer gives no section: " + section_error_.toStdString()).c_str(), 22);
    std::printf("turbolenza self-test: section %s, SS %d / PS %d control points, fit residual %.2e / %.2e c\n", sec->designation.c_str(),
                fit_.suction.control_points, fit_.pressure.control_points, fit_.suction.max_residual, fit_.pressure.max_residual);
    QApplication::processEvents();
    stack_->widget(kBlade)->grab().save(dir + "/tl_blade.png");
    // 2. the cascade at the layer's stagger and solidity, the inlet at zero incidence, M1 0.5
    showPage(kCascade);
    if (!cascade_) return fail("the cascade was not built", 23);
    beta1_->setValue(std::round(10.0 * cascade_->kappa_le * kDeg) / 10.0);
    mach_given_->setChecked(true);
    mach1_->setValue(0.5);
    refreshCascade();
    QApplication::processEvents();
    stack_->widget(kCascade)->grab().save(dir + "/tl_cascade.png");
    // 3. a very_coarse mesh
    showPage(kMesh);
    level_->setCurrentText("very_coarse");
    if (!generateMesh(true)) return fail(("the very_coarse mesh failed: " + mesh_error_->text().toStdString()).c_str(), 24);
    QApplication::processEvents();
    stack_->widget(kMesh)->grab().save(dir + "/tl_mesh.png");
    // 4. a short solve
    showPage(kSolver);
    max_rho_->setValue(passes);
    max_k_->setValue(passes);
    QApplication::processEvents();
    stack_->widget(kSolver)->grab().save(dir + "/tl_solver.png");
    startRun();
    if (!running()) return fail("the solve did not start", 25);
    QElapsedTimer clock;
    clock.start();
    while (running() || (ch_ && !ch_->done)) {
        QApplication::processEvents(QEventLoop::AllEvents, 50);
        if (clock.elapsed() > 600000) {
            stopRun();
            return fail("the solve took more than 10 minutes", 26);
        }
    }
    QApplication::processEvents();
    if (!result_) return fail("the solve returned no result", 27);
    if (records_.empty()) return fail("no pass was reported", 28);
    if (records_.size() != result_->records.size()) return fail("the live history and the run's records differ", 29);
    std::printf("turbolenza self-test: %zu passes reported (%s)\n", records_.size(),
                result_->converged ? "converged" : result_->error.c_str());
    grab().save(dir + "/tl_run.png");
    if (!result_->solution) return fail("the run has no solution to post-process", 30);
    // 5. post-processing windows, saved results
    for (auto* w : {res_win_, contour_win_, loading_win_})
        if (!w || !w->isVisible()) return fail("a post-processing window did not open", 31);
    {  // the Dunavant (1955) overlay: 11 + 10 measured points on the Mach loading, none without the option
        auto count = [this] {
            int n = 0;
            for (const auto& x : loading_plot_->series())
                if (x.name.contains("Dunavant (1955)")) n += static_cast<int>(x.pts.size());
            return n;
        };
        const int q0 = loading_q_->currentIndex();
        loading_q_->setCurrentIndex(0);
        loading_dunavant_->setChecked(true);
        const int on = count();
        loading_dunavant_->setChecked(false);
        const int off = count();
        loading_q_->setCurrentIndex(q0);
        if (on != 21 || off != 0) return fail("the Dunavant (1955) overlay is not 11 + 10 points on, 0 off", 47);
        auto points = [this](const char* key) {
            int n = 0;
            for (const auto& x : loading_plot_->series())
                if (x.name.contains(key)) n += static_cast<int>(x.pts.size());
            return n;
        };
        loading_q_->setCurrentIndex(0);
        loading_fig56_->setChecked(true);
        loading_fig57_->setChecked(true);
        const int n56 = points("Fig. 5-6"), n57 = points("Fig. 5-7");
        bool sep56 = false;
        for (const auto& m : loading_plot_->markers()) sep56 = sep56 || m.label == "Fig. 5-6 separation";
        loading_fig56_->setChecked(false);
        loading_fig57_->setChecked(false);
        const int n56_off = points("Fig. 5-6");
        bool has = false, marked = false;  // the boundary layer's separation on the loading, where the layer separates
        if (result_->viscous)
            for (const auto* d : {&result_->viscous->suction, &result_->viscous->pressure_side}) has = has || std::isfinite(d->separation_x_c);
        for (const auto& m : loading_plot_->markers()) marked = marked || m.label == "separation (BL)";
        loading_q_->setCurrentIndex(q0);
        if (n56 != 48 || n57 != 102 || !sep56 || n56_off != 0)
            return fail("the Aungier Fig. 5-6 / 5-7 overlays are not 24 + 24 / 51 + 51 points with the Fig. 5-6 separation", 48);
        if (has != marked) return fail("the boundary layer's separation is not marked on the loading", 49);
        // the boundary layer on the contours: both walls' delta* and delta at every blade station (x 3 blade copies)
        auto bl_points = [this] {
            int n = 0;
            for (const auto& x : contour_plot_->series())
                if (x.name.startsWith("boundary layer"))
                    for (const auto& p : x.pts) n += std::isfinite(p.x()) ? 1 : 0;
            return n;
        };
        contour_bl_->setChecked(true);
        const int bl_on = bl_points();
        contour_bl_->setChecked(false);
        const int bl_off = bl_points();
        const int stations = result_->solution->grid.last_blade_i - result_->solution->grid.first_blade_i + 1;
        if (bl_off != 0 || bl_on != (result_->viscous ? 3 * 2 * 2 * stations : 0))
            return fail("the boundary layer on the contours is not delta* and delta at every blade station of both walls", 50);
    }
    if (const char* why = readoutMismatch()) return fail(why, 61);
    QStringList files;
    try {
        files = saveResults(dir, true);
    } catch (const std::exception& e) {
        return fail(e.what(), 32);
    }
    for (const auto& f : files)
        if (!QFileInfo(f).exists() || QFileInfo(f).size() == 0) return fail(("missing or empty: " + f.toStdString()).c_str(), 33);
    // the one residual widget: it is in the Residuals window and back on the Run page when that closes
    if (residuals_->parentWidget() != res_win_) return fail("the residual plot is not in the Residuals window", 34);
    res_win_->close();
    QApplication::processEvents();
    if (residuals_->window() != this) return fail("the residual plot did not return to the Run page", 35);
    // 5b. not in v1: the contours' show grid (Aungier), with the readout and the markers still the run's
    if (const char* why = grid_overlay()) return fail(why, 63);
    if (const char* why = readoutMismatch()) return fail(why, 63);
    // 5c. not in v1: load the run just saved (inputs on the pages, the solution without a solve), then Run it again
    {
        const std::string saved = T::run_result_json(*result_).dump();
        const std::string saved_settings = T::case_settings_json(run_settings_).dump();
        const std::size_t saved_passes = result_->records.size();
        perturb();  // the load must set the pages
        QString rep;
        if (!loadRun(dir, &rep)) return fail(("the saved run was not loaded: " + rep.toStdString()).c_str(), 64);
        settle_mesh();
        std::printf("turbolenza self-test: load report: %s\n", qPrintable(QString(rep).replace('\n', " | ")));
        if (!result_ || T::run_result_json(*result_).dump() != saved) return fail("the loaded solution is not the saved one", 64);
        if (T::case_settings_json(settings()).dump() != saved_settings) return fail("the pages after the load do not give the run's settings", 64);
        if (case_name_->text() == "changed before the load") return fail("the load did not set the case name", 64);
        if (const char* why = readoutMismatch()) return fail(why, 64);
        if (const char* why = grid_overlay()) return fail(why, 64);
        const std::string loaded = without_clock(*result_);
        startRun();
        if (!running()) return fail("the solve of the loaded run did not start", 65);
        if (const int code = wait_run(65, "the solve of the loaded run")) return code;
        if (!result_ || without_clock(*result_) != loaded)
            return fail("Run after the load does not reproduce the saved run (the clock aside)", 65);
        std::printf("turbolenza self-test: load then Run reproduces the saved run: %zu passes\n", result_->records.size());
        // an older folder: export_run's files only (no case.json, no solution.json)
        const QString odir = QDir(dir).filePath("older");
        QDir().mkpath(odir);
        for (const char* name : {"run_summary.json", "convergence_history.csv"}) {
            QFile::remove(QDir(odir).filePath(name));
            if (!QFile::copy(QDir(dir).filePath(name), QDir(odir).filePath(name))) return fail("the older folder cannot be made", 66);
        }
        QString orep;
        if (!loadRun(odir, &orep)) return fail(("the older run was not loaded: " + orep.toStdString()).c_str(), 66);
        settle_mesh();
        std::printf("turbolenza self-test: older run report: %s\n", qPrintable(QString(orep).replace('\n', " | ")));
        if (result_ || records_.size() != saved_passes || !orep.contains("solution") || !orep.contains("blade"))
            return fail("the older run did not restore its history only, with the notes on the blade and the solution", 66);

        // back to the saved run for the next steps
        if (!loadRun(dir, &rep) || !result_) return fail("the saved run was not loaded again", 64);
        settle_mesh();
    }
    // 6. the boundary layer (one way) on the same case, solved to convergence: its window and files
    showPage(kSolver);
    viscous_->setChecked(true);
    bl_coupling_->setCurrentIndex(0);
    max_rho_->setValue(5000);
    max_k_->setValue(5000);
    startRun();
    if (!running()) return fail("the viscous solve did not start", 36);
    clock.restart();
    while (running() || (ch_ && !ch_->done)) {
        QApplication::processEvents(QEventLoop::AllEvents, 50);
        if (clock.elapsed() > 600000) {
            stopRun();
            return fail("the viscous solve took more than 10 minutes", 37);
        }
    }
    QApplication::processEvents();
    if (!result_ || !result_->viscous || result_->viscous->suction.x_c.empty())
        return fail(("the viscous run has no boundary layer: " + (result_ ? result_->error : std::string("no result"))).c_str(), 38);
    if (!bl_win_ || !bl_win_->isVisible()) return fail("the Boundary layer window did not open", 39);
    std::printf("turbolenza self-test: one-way boundary layer, transition SS %.3f / PS %.3f, loss %.4f\n",
                result_->viscous->suction.transition_x_c, result_->viscous->pressure_side.transition_x_c,
                result_->viscous->loss_omega);
    // the abscissa f: the plot's suction series runs from f = 0 to f = 1 at the layer's stations
    {
        const int x0 = bl_x_->currentIndex();
        bl_x_->setCurrentIndex(1);
        QApplication::processEvents();
        const QStringList rows = bl_plot_->csv().split('\n', Qt::SkipEmptyParts);
        std::vector<double> xs;
        for (const QString& row : rows)
            if (row.startsWith("suction surface,")) xs.push_back(row.section(',', 1, 1).toDouble());
        const auto& f = result_->viscous->suction.f;
        const bool label = rows.size() > 1 && rows[1].contains("blade-station fraction f");
        if (!label || xs.size() < 2 || xs.size() > f.size() || f.front() != 0.0 || f.back() != 1.0 || xs.front() != f.front() ||
            xs.back() != f.back())
            return fail("the Boundary layer plot on the station fraction f does not run over the layer's f = 0 .. 1", 45);
        // the event markers sit at the layers' f (they vanish when the plot looks for them at x/c)
        auto marked = [&](const char* name, double x) {
            for (const PointMarker& m : bl_plot_->markers())
                if (m.label == name && m.p.x() == x) return true;
            return false;
        };
        for (const auto* d : {&result_->viscous->suction, &result_->viscous->pressure_side}) {
            if (std::isfinite(d->transition_f) && !marked("transition", d->transition_f))
                return fail("the Boundary layer plot on f has no transition marker at the layer's transition f", 46);
            if (std::isfinite(d->separation_f) && !marked("separation", d->separation_f))
                return fail("the Boundary layer plot on f has no separation marker at the layer's separation f", 46);
            if (std::isfinite(d->laminar_separation_f) && !marked("laminar separation", d->laminar_separation_f))
                return fail("the Boundary layer plot on f has no laminar separation marker at its f", 46);
        }
        if (!std::isfinite(result_->viscous->suction.transition_f))
            return fail("the self-test case has no suction-surface transition to mark", 46);
        std::printf("turbolenza self-test: boundary layer on f, %zu points, f %.3f .. %.3f, transition SS f %.3f / PS f %.3f\n",
                    xs.size(), xs.front(), xs.back(), result_->viscous->suction.transition_f,
                    result_->viscous->pressure_side.transition_f);
        bl_x_->setCurrentIndex(x0);
    }
    const QString vdir = QDir(dir).filePath("viscous");
    QDir().mkpath(vdir);
    QStringList vfiles;
    try {
        vfiles = saveResults(vdir, true);
    } catch (const std::exception& e) {
        return fail(e.what(), 40);
    }
    for (const char* name :
         {"bl_suction.csv", "bl_pressure.csv", "bl_history.csv", "bl_H.png", "bl_H_f.png", "bl_history_change.png"})
        if (!QFileInfo(QDir(vdir).filePath(name)).exists()) return fail((std::string("missing: ") + name).c_str(), 41);
    if (const int code = reload(vdir, 68)) return code;  // the boundary layer's run loaded again
    if (!result_->viscous || !bl_win_ || !bl_win_->isVisible()) return fail("the loaded viscous run has no boundary layer window", 68);
    viscous_->setChecked(false);
    // 6. not in v1: the Mid layer on its stream surface, a rotating row (rpm for beta1 about kappa_LE), its mesh
    showPage(kCascade);
    surface_->setCurrentIndex(1);
    row_->setCurrentIndex(1);
    mach_abs_->setValue(0.3);
    alpha1_->setValue(0.0);
    const auto* blade = streamBlade();
    if (!blade) return fail(("the layer gives no stream-surface blade: " + stream_error_.toStdString()).c_str(), 42);
    {
        const T::Cascade c = T::make_cascade(*blade);
        const double r_in = blade->chord * blade->sheet->radius(-ext_up_->value());
        const T::VelocityTriangle t0 = T::velocity_triangle(1000.0, 0.0, 0.3, pt_->value(), tt_->value(),
                                                            T::PerfectGas(gamma_->value(), gas_r_->value()), r_in);
        rpm_->setValue(std::round(t0.C_m * std::tan(c.kappa_le) / r_in * 60.0 / (2.0 * std::numbers::pi)));
    }
    refreshCascade();
    QApplication::processEvents();
    stack_->widget(kCascade)->grab().save(dir + "/tl_cascade_rotor.png");
    showPage(kMesh);
    if (!generateMesh(true)) return fail(("the rotor mesh failed: " + mesh_error_->text().toStdString()).c_str(), 43);
    if (!mesh_case_ || !mesh_case_->triangle) return fail("the rotor case has no velocity triangle", 44);
    std::printf("turbolenza self-test: rotor %s at %.0f rpm, beta1 %.4f deg, M1_rel %.4f, %d x %d nodes\n",
                blade->source.c_str(), rpm_->value(), mesh_case_->triangle->beta * kDeg, mesh_case_->triangle->mach_relative,
                mesh_case_->grid.n_m(), mesh_case_->grid.n_eta());
    QApplication::processEvents();
    stack_->widget(kMesh)->grab().save(dir + "/tl_mesh_rotor.png");
    surface_->setCurrentIndex(0);
    row_->setCurrentIndex(0);
    // 7. not in v1: the ENIGMAgrid H-grid family (the general solver): its mesh, a short solve, its files
    showPage(kMesh);
    family_->setCurrentIndex(2);
    if (!generateMesh(true)) return fail(("the H-grid mesh failed: " + mesh_error_->text().toStdString()).c_str(), 51);
    if (!mesh_case_ || !mesh_case_->hgrid) return fail("the H-grid case has no H-grid", 52);
    std::printf("turbolenza self-test: H-grid %d x %d, Kutta column i = %d (x/c %.5f / %.5f)\n", mesh_case_->hgrid->ni,
                mesh_case_->hgrid->nj, mesh_case_->hgrid->i_kutta, mesh_case_->hgrid->kutta_x_c_lower,
                mesh_case_->hgrid->kutta_x_c_upper);
    QApplication::processEvents();
    stack_->widget(kMesh)->grab().save(dir + "/tl_mesh_hgrid.png");
    {
        // 7b. not in v1: the H-grid's live preview (schedulePreview).  Three quick changes of x_K inside the 250 ms
        // debounce give exactly one build and no solve; a refused value (x_F above x_K) gives one build that keeps the
        // last valid mesh and shows the refusal; a programmatic update (setHGridControls) gives none.
        auto settle = [&] {
            QElapsedTimer t;
            t.start();
            while (t.elapsed() < 400 || previewBusy()) {
                QApplication::processEvents(QEventLoop::AllEvents, 20);
                if (t.elapsed() > 120000) return false;
            }
            return true;
        };
        if (!settle()) return fail("the H-grid preview did not settle", 57);
        const int b0 = meshBuilds();
        const double kx0 = hg_kx_->value();
        for (const double x : {kx0 - 0.002, kx0 - 0.004, kx0 - 0.006}) {
            hg_kx_->setValue(x);  // as the user's spin box steps do
            QApplication::processEvents(QEventLoop::AllEvents, 20);
        }
        if (!settle()) return fail("the H-grid preview did not settle", 57);
        const bool one = meshBuilds() == b0 + 1;
        const bool current = mesh_case_ && mesh_case_->hgrid && mesh_case_->settings.hgrid.kutta_x == hg_kx_->value() &&
                             mesh_error_->text().isEmpty();
        std::printf("turbolenza self-test: H-grid live preview: 3 changes -> %d build(s), x_K %.4f shown, solve %s\n",
                    meshBuilds() - b0, current ? mesh_case_->settings.hgrid.kutta_x : -1.0, running() ? "RUNNING" : "none");
        if (!one || !current || running()) return fail("the H-grid live preview did not build exactly once (or started a solve)", 58);
        const int b1 = meshBuilds();
        const double fx0 = hg_fx_->value();
        const int series0 = static_cast<int>(grid_plot_->series().size());
        hg_fx_->setValue(0.995);  // above x_K: refused
        if (!settle()) return fail("the H-grid preview did not settle", 57);
        const bool kept = mesh_case_ && mesh_case_->hgrid && mesh_case_->settings.hgrid.first_x == fx0 &&
                          mesh_error_->text().contains("out of order") && series0 > 0 &&
                          static_cast<int>(grid_plot_->series().size()) == series0;  // the preview still drawn
        std::printf("turbolenza self-test: H-grid refused value: %d build(s), last mesh kept %s, message \"%s\"\n",
                    meshBuilds() - b1, kept ? "yes" : "NO", qPrintable(mesh_error_->text().left(120)));
        if (meshBuilds() != b1 + 1 || !kept || running()) return fail("a refused H-grid value did not keep the last mesh", 59);
        const int b2 = meshBuilds();
        T::HGridSettings defaults;
        setHGridControls(defaults);  // programmatic: no preview
        if (!settle()) return fail("the H-grid preview did not settle", 57);
        std::printf("turbolenza self-test: H-grid programmatic update: %d build(s)\n", meshBuilds() - b2);
        if (meshBuilds() != b2) return fail("a programmatic update of the H-grid controls started a build", 60);
        if (!generateMesh(true)) return fail(("the H-grid mesh failed: " + mesh_error_->text().toStdString()).c_str(), 51);
    }
    showPage(kSolver);
    max_rho_->setValue(passes);
    max_k_->setValue(passes);
    startRun();
    if (!running()) return fail("the H-grid solve did not start", 53);
    clock.restart();
    while (running() || (ch_ && !ch_->done)) {
        QApplication::processEvents(QEventLoop::AllEvents, 50);
        if (clock.elapsed() > 600000) {
            stopRun();
            return fail("the H-grid solve took more than 10 minutes", 54);
        }
    }
    QApplication::processEvents();
    if (!result_ || !result_->hgrid || !result_->solution || records_.empty())
        return fail(("the H-grid run has no general-solver result: " + (result_ ? result_->error : std::string("no result"))).c_str(), 55);
    std::printf("turbolenza self-test: H-grid run, %zu passes (%s), %d exit rebuilds\n", records_.size(),
                result_->converged ? "converged" : result_->error.c_str(), result_->hgrid->mesh_rebuilds);
    grab().save(dir + "/tl_run_hgrid.png");
    if (const char* why = readoutMismatch()) return fail(why, 62);
    // 7c. not in v1: show grid stayed on through the runs; on the H-grid it is the rebuilt mesh at the final beta_out
    if (!contour_grid_->isChecked()) return fail("show grid did not stay on between runs", 67);
    if (const char* why = grid_overlay()) return fail(why, 67);
    if (mesh_case_ && mesh_case_->grid.node_y.same_shape(result_->solution->grid.node_y) &&
        result_->solution->exit_angle != mesh_case_->exit_angle_start) {
        if (mesh_case_->grid.node_y.v == result_->solution->grid.node_y.v)
            return fail("the H-grid overlay is the Mesh page's preview, not the solution's rebuilt mesh", 67);
        std::printf("turbolenza self-test: H-grid overlay at beta_out %.4f deg, the preview at %.4f deg: different meshes\n",
                    result_->solution->exit_angle * kDeg, mesh_case_->exit_angle_start * kDeg);
    }
    if (const char* why = readoutMismatch()) return fail(why, 67);
    {
        const QString hdir = QDir(dir).filePath("hgrid");
        QDir().mkpath(hdir);
        QStringList hfiles;
        try {
            hfiles = saveResults(hdir, true);
        } catch (const std::exception& e) {
            return fail(e.what(), 56);
        }
        for (const auto& f : hfiles)
            if (!QFileInfo(f).exists() || QFileInfo(f).size() == 0) return fail(("missing or empty: " + f.toStdString()).c_str(), 56);
        if (const int code = reload(hdir, 69)) return code;  // the H-grid run loaded again: its grid is the rebuilt mesh
        if (!result_->hgrid) return fail("the loaded H-grid run has no H-grid data", 69);
        if (const char* why = grid_overlay()) return fail(why, 69);
    }
    family_->setCurrentIndex(0);
    std::printf("turbolenza self-test OK: %lld + %lld files in %s\n", static_cast<long long>(files.size()),
                static_cast<long long>(vfiles.size()), qPrintable(dir));
    return 0;
}

}  // namespace Designer
