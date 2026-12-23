#include "MainWindow.hpp"
#include <QDockWidget>
#include <QTextEdit>
#include <QTreeWidget>
#include <QLabel>
#include <QMenuBar>
#include "cfd/geometry/Domain.hpp"
#include "cfd/mesh/CartesianMesh.hpp"
#include "cfd/solver/NavierStokesSolver.hpp"
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QHBoxLayout>
#include <QMessageBox>
#include <QPushButton>
#include <QTableWidget>
#include <QVBoxLayout>
#include <QWidget>
#include <QPainter>
#include <QStatusBar>
#include <QComboBox>
#include <QCheckBox>
#include <QLineEdit>
#include <QTabWidget>
#include <QItemSelectionModel>
#include <QRegularExpression>
#include <QFileDialog>
#include <QFileInfo>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QSaveFile>
#include <QCoreApplication>
#include <QEventLoop>
#include <QLinearGradient>
#include <QImage>
#include <QWheelEvent>
#include <optional>
#include <atomic>
#include <vector>
#include <unordered_map>
#include <memory>
#include <unordered_set>
#include <functional>
#include <limits>

namespace {
QTableWidgetItem* cell(const QString& value) { return new QTableWidgetItem(value); }

struct PatchConditions {
  bool fixedVelocity=false,fixedPressure=false;
  double u=0,v=0,p=0;
  QString types() const { return QString("Velocity: %1; Pressure: %2").arg(fixedVelocity?"Fixed value":"Zero gradient").arg(fixedPressure?"Fixed value":"Zero gradient"); }
  QString values() const {
    QStringList values;
    if(fixedVelocity){values<<QString("u=%1").arg(u,0,'g',17)<<QString("v=%1").arg(v,0,'g',17);}
    if(fixedPressure)values<<QString("p=%1").arg(p,0,'g',17);
    return values.empty()?"—":values.join(", ");
  }
};
PatchConditions parsePatchConditions(const QString& text) {
  PatchConditions bc;
  bc.fixedVelocity=text.startsWith("No-slip")||text.startsWith("Moving wall")||text.startsWith("Velocity inlet")||text.contains("Velocity: Fixed value");
  bc.fixedPressure=text.startsWith("Pressure outlet")||text.contains("Pressure: Fixed value");
  auto value=[&](const QString& key){QRegularExpression pattern(key+"=([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)");const auto match=pattern.match(text);return match.hasMatch()?match.captured(1).toDouble():0.;};
  bc.u=value("u");bc.v=value("v");bc.p=value("p");return bc;
}

class NumericItem final : public QTableWidgetItem { public: explicit NumericItem(int value) : QTableWidgetItem(QString::number(value)), value_(value) {} bool operator<(const QTableWidgetItem& other) const override { return value_ < other.text().toInt(); } private: int value_; };
class CompactDoubleSpinBox final : public QDoubleSpinBox {
public:
  void setMinimumFractionDigits(int digits) { minimumFractionDigits_=std::max(0,digits); lineEdit()->setText(textFromValue(value())); }
protected:
  QString textFromValue(double value) const override {
    QString text=QString::number(value,'f',decimals());
    const int decimalPoint=text.indexOf('.');
    while(decimalPoint>=0&&text.endsWith('0')&&text.size()-decimalPoint-1>minimumFractionDigits_)text.chop(1);
    if(text.endsWith('.'))text.chop(1);
    if(minimumFractionDigits_>0&&!text.contains('.'))text+='.';
    const int point=text.indexOf('.');
    while(point>=0&&text.size()-point-1<minimumFractionDigits_)text+='0';
    return text;
  }
private:
  int minimumFractionDigits_{};
};
void addBlockRow(QTableWidget* table) {
  const int row = table->rowCount(); table->insertRow(row);
  table->setItem(row, 0, cell(QString("Block_%1").arg(row + 1)));
  table->setItem(row, 1, cell("0.0")); table->setItem(row, 2, cell("0.0"));
  table->setItem(row, 3, cell("1.0")); table->setItem(row, 4, cell("1.0"));
}

class ResidualPlot final : public QWidget {
public:
  explicit ResidualPlot(QWidget* parent=nullptr) : QWidget(parent) { setMinimumSize(300, 180); }
  void clear() { points_.clear(); update(); }
  void setSeriesVisible(int series, bool visible) { visible_[series]=visible; update(); }
  void append(int step, double u, double v, double divergence) {
    points_.push_back({step, u, v, divergence}); update();
  }
protected:
  void paintEvent(QPaintEvent*) override {
    QPainter p(this); p.fillRect(rect(), QColor(35,39,45)); p.setRenderHint(QPainter::Antialiasing);
    const QRectF graph(75, 30, std::max(1, width()-105), std::max(1, height()-90));
    p.setPen(Qt::white);
    if(points_.empty()) { p.drawText(graph, Qt::AlignCenter, "Run a simulation to display residuals."); return; }
    double low=std::numeric_limits<double>::infinity(), high=-low;
    for(const auto& point:points_) {
      const double values[]={point.u,point.v,point.divergence};
      for(int series=0;series<3;++series) {
        const double value=values[series];
        if(visible_[series] && std::isfinite(value) && value>0) { const double exponent=std::log10(value); low=std::min(low,exponent); high=std::max(high,exponent); }
      }
    }
    if(!std::isfinite(low)) { p.drawText(graph,Qt::AlignCenter,"No positive values in the selected residuals."); return; }
    low=std::floor(low); high=std::ceil(high); if(high<=low) high=low+1;
    p.setPen(QColor(110,115,120)); p.drawRect(graph);
    for(int tick=0;tick<=4;++tick) {
      const double exponent=high-(high-low)*tick/4.0, y=graph.top()+graph.height()*tick/4.0;
      p.drawLine(QPointF(graph.left(),y),QPointF(graph.right(),y));
      p.setPen(Qt::white); p.drawText(QRectF(0,y-8,graph.left()-6,16),Qt::AlignRight|Qt::AlignVCenter,QString::number(std::pow(10.0,exponent),'e',1)); p.setPen(QColor(110,115,120));
    }
    const int first=points_.front().step,last=points_.back().step;
    const int labelWidth=std::max(p.fontMetrics().horizontalAdvance(QString::number(first)),
                                 p.fontMetrics().horizontalAdvance(QString::number(last)))+16;
    const int intervals=std::min(last-first,std::max(1,int(graph.width()/labelWidth)));
    for(int tick=0;tick<=intervals;++tick) {
      const int step=intervals==0?first:first+int(std::lround(double(last-first)*tick/intervals));
      const double x=graph.left()+graph.width()*(last==first?0.5:double(step-first)/(last-first));
      p.setPen(QColor(65,70,78)); p.drawLine(QPointF(x,graph.top()),QPointF(x,graph.bottom()));
      p.setPen(Qt::white); p.drawLine(QPointF(x,graph.bottom()),QPointF(x,graph.bottom()+5));
      const double left=std::clamp(x-labelWidth/2.0,0.0,double(width()-labelWidth));
      p.drawText(QRectF(left,graph.bottom()+7,labelWidth,20),Qt::AlignCenter,QString::number(step));
    }
    p.setPen(Qt::white); p.drawText(QRectF(graph.left(),graph.bottom()+30,graph.width(),20),Qt::AlignCenter,"Time step");
    for(int series=0;series<3;++series) {
      if(!visible_[series]) continue;
      p.setPen(QPen(series==0?QColor(255,165,0):series==1?QColor(0,220,255):QColor(100,230,100),1.5));
      bool previousValid=false; QPointF previous;
      for(const auto& point:points_) {
        const double value=series==0?point.u:series==1?point.v:point.divergence;
        if(!std::isfinite(value)||value<=0) { previousValid=false; continue; }
        const double x=graph.left()+graph.width()*(last==first?0.5:double(point.step-first)/(last-first));
        const double y=graph.bottom()-graph.height()*(std::log10(value)-low)/(high-low);
        const QPointF current(x,y); if(previousValid) p.drawLine(previous,current); else p.drawPoint(current);
        previous=current; previousValid=true;
      }
    }
  }
private:
  struct Point { int step; double u,v,divergence; };
  std::vector<Point> points_;
  bool visible_[3]{true,true,true};
};

class MeshLegend final : public QWidget {
public:
  explicit MeshLegend(QWidget* parent=nullptr):QWidget(parent){hide();}
  void setRange(double low,double high){low_=low;high_=high;show();update();}
protected:
  void paintEvent(QPaintEvent*) override {QPainter p(this);p.fillRect(rect(),QColor(35,39,45));const QRect bar(30,18,24,std::max(40,height()-54));QLinearGradient g(bar.topLeft(),bar.bottomLeft());g.setColorAt(0,QColor(255,0,0));g.setColorAt(.5,QColor(0,255,255));g.setColorAt(1,QColor(0,0,255));p.fillRect(bar,g);p.setPen(Qt::white);p.drawRect(bar);p.drawText(62,bar.top()+10,QString::number(high_,'f',5));p.drawText(62,bar.bottom(),QString::number(low_,'f',5));}
private: double low_{},high_{};
};

class MeshView final : public QWidget {
public:
  explicit MeshView(QWidget* parent = nullptr) : QWidget(parent) { setMinimumSize(500, 400); setMouseTracking(true); legend_=new MeshLegend(this); }
  void setMesh(cfd::CartesianMesh mesh) { mesh_ = std::move(mesh); clearScalarField(); selectedFaces_.clear(); zoom_ = 1.0; pan_ = {}; update(); }
  void clearMesh() { mesh_.reset(); boundaryColours_.clear(); selectedFaces_.clear(); clearScalarField(); zoom_ = 1.0; pan_ = {}; update(); }
  void setBoundaryColours(std::unordered_map<int, QColor> colours) { boundaryColours_ = std::move(colours); for(auto it=selectedFaces_.begin();it!=selectedFaces_.end();) { if(boundaryColours_.contains(*it)) it=selectedFaces_.erase(it); else ++it; } update(); }
  void setScalarField(std::vector<double> values, QString name) { scalar_=std::move(values); scalarName_=std::move(name);const auto range=std::minmax_element(scalar_.begin(),scalar_.end());scalarLow_=*range.first;scalarHigh_=*range.second;const double magnitude=std::max({1.0,std::abs(scalarLow_),std::abs(scalarHigh_)});uniformScalar_=std::abs(scalarHigh_-scalarLow_)<1e-6*magnitude;legend_->setRange(scalarLow_,scalarHigh_);positionLegend();update(); }
  void clearScalarField() { vectorU_.clear(); vectorV_.clear(); scalar_.clear(); scalarName_.clear();legend_->hide(); update(); }
  bool hasScalarField() const { return !scalar_.empty(); }
  void setVelocityVectors(const std::vector<double>& u, const std::vector<double>& v) { vectorU_=u; vectorV_=v; update(); }
  void configureVectors(bool visible, double size, int stride) { vectorsVisible_=visible; vectorSize_=size; vectorStride_=stride; update(); }
  double scaleMinimum() const { return scalarLow_; }
  double scaleMaximum() const { return scalarHigh_; }
  void setScalarRange(double low, double high) { scalarLow_=low;scalarHigh_=high;uniformScalar_=low==high;legend_->setRange(low,high);update(); }
  void resetScalarRange() {
    if(scalar_.empty())return;
    const auto range=std::minmax_element(scalar_.begin(),scalar_.end());
    setScalarRange(*range.first,*range.second);
    const double magnitude=std::max({1.0,std::abs(scalarLow_),std::abs(scalarHigh_)});
    uniformScalar_=std::abs(scalarHigh_-scalarLow_)<1e-6*magnitude;
  }
  void setFaceSelectionHandler(std::function<void(std::vector<int>)> handler) { selectionHandler_ = std::move(handler); }
  void clearFaceSelection() { selectedFaces_.clear(); if(selectionHandler_) selectionHandler_({}); update(); }
  void zoomIn() { zoom_ = std::min(20.0, zoom_ * 1.25); update(); }
  void zoomOut() { zoom_ = std::max(0.15, zoom_ / 1.25); update(); }
  void resetView() { zoom_ = 1.0; pan_ = {}; update(); }
protected:
  void paintEvent(QPaintEvent*) override {
    QPainter painter(this); painter.fillRect(rect(), QColor(35, 39, 45));
    if (!mesh_) { painter.setPen(Qt::lightGray); painter.drawText(rect(), Qt::AlignCenter, "Generate a mesh to display it here."); return; }
    int minI = mesh_->cell(0).i, maxI = minI, minJ = mesh_->cell(0).j, maxJ = minJ;
    for (int id = 1; id < mesh_->cellCount(); ++id) { const auto& c = mesh_->cell(id); minI = std::min(minI, c.i); maxI = std::max(maxI, c.i); minJ = std::min(minJ, c.j); maxJ = std::max(maxJ, c.j); }
    const double physicalWidth = (maxI - minI + 1) * mesh_->dx();
    const double physicalHeight = (maxJ - minJ + 1) * mesh_->dy();
    const double sx = (width() - 60.0) / physicalWidth, sy = (height() - 60.0) / physicalHeight;
    const double scale = std::max(2.0, std::min(sx, sy) * zoom_);
    const QPointF origin(width() / 2.0 + pan_.x() - scale * mesh_->dx() * (minI + maxI + 1) / 2.0,
                         height() / 2.0 + pan_.y() + scale * mesh_->dy() * (minJ + maxJ + 1) / 2.0);
    auto point = [&](double i, double j) { return QPointF(origin.x() + i * mesh_->dx() * scale, origin.y() - j * mesh_->dy() * scale); };
    painter.setPen(QPen(QColor(95, 115, 130), 1));
    const double lo=scalarLow_,hi=scalarHigh_; for (int id = 0; id < mesh_->cellCount(); ++id) { const auto& c = mesh_->cell(id); QColor fill(45, 125, 180, 120); if(!scalar_.empty()){const double t=uniformScalar_?.5:std::clamp((scalar_[id]-lo)/(hi-lo),0.0,1.0);fill=QColor(int(255*t),int(255*(1-std::abs(2*t-1))),int(255*(1-t)));} else for (int q=0;q<4;++q) if (const auto it=boundaryColours_.find(id*4+q);it!=boundaryColours_.end()) { fill=it->second; fill.setAlpha(145); break; } painter.setBrush(fill); painter.setPen(QPen(QColor(95,115,130),1)); QRectF r(point(c.i, c.j + 1), point(c.i + 1, c.j)); painter.drawRect(r.normalized()); }
    for (const auto& face : mesh_->externalFaces()) { const auto& c = mesh_->cell(face.cell); const int key=face.cell*4+static_cast<int>(face.direction); const auto it=boundaryColours_.find(key); painter.setPen(QPen(selectedFaces_.contains(key)?Qt::white:(it==boundaryColours_.end()?QColor(255,193,7):it->second), selectedFaces_.contains(key)?4:2)); QPointF a, b; switch (face.direction) { case cfd::Direction::West: a=point(c.i,c.j); b=point(c.i,c.j+1); break; case cfd::Direction::East: a=point(c.i+1,c.j); b=point(c.i+1,c.j+1); break; case cfd::Direction::South: a=point(c.i,c.j); b=point(c.i+1,c.j); break; case cfd::Direction::North: a=point(c.i,c.j+1); b=point(c.i+1,c.j+1); break; } painter.drawLine(a,b); }
    if(vectorsVisible_ && vectorU_.size()==static_cast<size_t>(mesh_->cellCount()) && vectorV_.size()==vectorU_.size()) {
      double maxSpeed=0;
      for(size_t k=0;k<vectorU_.size();++k) { const double speed=std::hypot(vectorU_[k],vectorV_[k]); if(std::isfinite(speed))maxSpeed=std::max(maxSpeed,speed); }
      if(maxSpeed>0) {
        painter.save(); painter.setRenderHint(QPainter::Antialiasing);
        const double length=vectorSize_*scale*std::min(mesh_->dx(),mesh_->dy());
        for(int k=0;k<mesh_->cellCount();++k) {
          const auto& c=mesh_->cell(k);
          if((c.i-minI)%vectorStride_ || (c.j-minJ)%vectorStride_)continue;
          const double speed=std::hypot(vectorU_[k],vectorV_[k]);
          if(!std::isfinite(speed)||speed==0)continue;
          const QPointF centre=point(c.i+.5,c.j+.5);
          const QPointF delta(length*vectorU_[k]/maxSpeed,-length*vectorV_[k]/maxSpeed);
          const QPointF start=centre-delta*.5, end=centre+delta*.5;
          const double arrowLength=std::hypot(delta.x(),delta.y());
          const QPointF direction=delta/arrowLength, normal(-direction.y(),direction.x());
          const double head=std::min(7.0,arrowLength*.3);
          for(int pass=0;pass<2;++pass) {
            painter.setPen(QPen(pass==0?Qt::black:Qt::white,pass==0?3.5:1.5,Qt::SolidLine,Qt::RoundCap));
            painter.drawLine(start,end);
            painter.drawLine(end,end-direction*head+normal*head*.5);
            painter.drawLine(end,end-direction*head-normal*head*.5);
          }
        }
        painter.restore();
      }
    }
    if (selecting_) { painter.setPen(QPen(Qt::white,1,Qt::DashLine)); painter.setBrush(QColor(255,255,255,30)); painter.drawRect(QRect(selectionStart_,selectionEnd_).normalized()); }
    painter.setPen(Qt::white); painter.drawText(12, 22, scalar_.empty()?QString("%1 active cells | scroll: zoom | drag: pan").arg(mesh_->cellCount()):QString("%1 | min=%2 max=%3").arg(scalarName_).arg(QString::number(lo,'f',5)).arg(QString::number(hi,'f',5)));
  }
  void wheelEvent(QWheelEvent* event) override { zoom_ = std::clamp(zoom_ * (event->angleDelta().y() > 0 ? 1.15 : 1.0 / 1.15), 0.15, 20.0); update(); }
  void resizeEvent(QResizeEvent*) override { positionLegend(); }
  void mousePressEvent(QMouseEvent* event) override { last_=event->pos(); if(mesh_ && (event->modifiers()&(Qt::ControlModifier|Qt::MetaModifier))) { selecting_=true; selectionStart_=selectionEnd_=event->pos(); update(); } }
  void mouseMoveEvent(QMouseEvent* event) override { if(!(event->buttons()&Qt::LeftButton))return; if(selecting_){selectionEnd_=event->pos();update();}else{pan_+=event->pos()-last_;last_=event->pos();update();} }
  void mouseReleaseEvent(QMouseEvent* event) override {
    if (!selecting_ || !mesh_) return;
    selectionEnd_ = event->pos();
    const bool toggle = (selectionStart_ - selectionEnd_).manhattanLength() < 10;
    QRect area(selectionStart_, selectionEnd_); if (toggle) area.adjust(-8, -8, 8, 8);
    int minI=mesh_->cell(0).i,maxI=minI,minJ=mesh_->cell(0).j,maxJ=minJ;
    for(int id=1; id<mesh_->cellCount(); ++id) { const auto& c=mesh_->cell(id); minI=std::min(minI,c.i); maxI=std::max(maxI,c.i); minJ=std::min(minJ,c.j); maxJ=std::max(maxJ,c.j); }
    const double physicalWidth=(maxI-minI+1)*mesh_->dx(), physicalHeight=(maxJ-minJ+1)*mesh_->dy();
    const double scale=std::max(2.0,std::min((width()-60.0)/physicalWidth,(height()-60.0)/physicalHeight)*zoom_);
    const QPointF origin(width()/2.0+pan_.x()-scale*mesh_->dx()*(minI+maxI+1)/2.0,
                         height()/2.0+pan_.y()+scale*mesh_->dy()*(minJ+maxJ+1)/2.0);
    auto point=[&](double i,double j){ return QPointF(origin.x()+i*mesh_->dx()*scale,origin.y()-j*mesh_->dy()*scale); };
    int nearestKey=-1; double nearestDistance=8.0;
    for(const auto& f:mesh_->externalFaces()) {
      const auto& c=mesh_->cell(f.cell); QPointF a,b;
      switch(f.direction) { case cfd::Direction::West:a=point(c.i,c.j);b=point(c.i,c.j+1);break; case cfd::Direction::East:a=point(c.i+1,c.j);b=point(c.i+1,c.j+1);break; case cfd::Direction::South:a=point(c.i,c.j);b=point(c.i+1,c.j);break; case cfd::Direction::North:a=point(c.i,c.j+1);b=point(c.i+1,c.j+1);break; }
      const int key=f.cell*4+static_cast<int>(f.direction);
      if(toggle) { const bool vertical=std::abs(a.x()-b.x())<0.5; const double distance=vertical?std::hypot(std::abs(a.x()-event->position().x()),std::max({std::min(a.y(),b.y())-event->position().y(),0.0,event->position().y()-std::max(a.y(),b.y())})):std::hypot(std::abs(a.y()-event->position().y()),std::max({std::min(a.x(),b.x())-event->position().x(),0.0,event->position().x()-std::max(a.x(),b.x())})); if(distance<nearestDistance){nearestDistance=distance;nearestKey=key;} continue; }
      const QRect rect=area.normalized(); const bool vertical=std::abs(a.x()-b.x())<0.5;
      const bool hit=vertical ? (a.x()>=rect.left()&&a.x()<=rect.right()&&std::max(a.y(),b.y())>=rect.top()&&std::min(a.y(),b.y())<=rect.bottom()) : (a.y()>=rect.top()&&a.y()<=rect.bottom()&&std::max(a.x(),b.x())>=rect.left()&&std::min(a.x(),b.x())<=rect.right());
      if(hit) selectedFaces_.insert(key);
    }
    if(toggle&&nearestKey>=0){if(selectedFaces_.contains(nearestKey))selectedFaces_.erase(nearestKey);else selectedFaces_.insert(nearestKey);}
    selecting_=false; if(selectionHandler_)selectionHandler_({selectedFaces_.begin(),selectedFaces_.end()}); update();
  }
private:
  std::vector<double> vectorU_,vectorV_;
  bool vectorsVisible_{false};
  double vectorSize_{2.0};
  int vectorStride_{1};
  void positionLegend(){if(legend_)legend_->setGeometry(width()-175,55,165,std::max(160,height()-125));} std::optional<cfd::CartesianMesh> mesh_; std::vector<double> scalar_; QString scalarName_; MeshLegend* legend_{}; double scalarLow_{},scalarHigh_{}; bool uniformScalar_{}; std::unordered_map<int,QColor> boundaryColours_; std::unordered_set<int> selectedFaces_; std::function<void(std::vector<int>)> selectionHandler_; bool selecting_{}; QPoint selectionStart_,selectionEnd_; double zoom_{1.0}; QPointF pan_; QPoint last_;
};

}

MainWindow::MainWindow() {
  setWindowTitle("CFD2D — Untitled"); resize(1200, 760);
  auto* tree = new QTreeWidget; tree->setHeaderLabel("Case");
  for (auto s : {"Geometry", "Mesh", "Fluid", "Boundaries", "Initial conditions", "Solver", "Results"}) new QTreeWidgetItem(tree, {s});
  auto* left = new QDockWidget("Case", this); left->setWidget(tree); addDockWidget(Qt::LeftDockWidgetArea, left);

  auto* geometry = new QWidget; auto* layout = new QVBoxLayout(geometry);
  auto* table = new QTableWidget(0, 5); table->setHorizontalHeaderLabels({"ID", "x", "y", "width", "height"}); layout->addWidget(table);
  auto* controls = new QHBoxLayout; auto* add = new QPushButton("Add block"); auto* remove = new QPushButton("Remove selected"); controls->addWidget(add); controls->addWidget(remove); layout->addLayout(controls);
  auto* grid = new QWidget; auto* gridForm = new QFormLayout(grid); auto* dx = new QDoubleSpinBox; auto* dy = new QDoubleSpinBox;
  for (auto* spin : {dx, dy}) { spin->setDecimals(8); spin->setRange(1e-8, 1e6); spin->setValue(0.01); }
  gridForm->addRow("dx", dx); gridForm->addRow("dy", dy); layout->addWidget(grid);
  auto* generate = new QPushButton("Generate mesh / validate geometry"); layout->addWidget(generate);
  geometry->setMinimumWidth(420);
  auto* geometryDock = new QDockWidget("Geometry", this); geometryDock->setWidget(geometry); geometryDock->setMinimumWidth(420); addDockWidget(Qt::RightDockWidgetArea, geometryDock);
  auto* viewer = new MeshView(this); setCentralWidget(viewer);
  auto currentMesh=std::make_shared<std::optional<cfd::CartesianMesh>>(); auto latestFields=std::make_shared<std::optional<cfd::Fields>>();
  struct SavedField { int step; double time; cfd::Fields fields; };
  auto savedFields=std::make_shared<std::vector<SavedField>>();auto* savedStep=new QComboBox;
  auto* meshInfo = new QLabel("No mesh generated yet."); meshInfo->setWordWrap(true);
  auto* meshPanel = new QWidget; auto* meshLayout = new QVBoxLayout(meshPanel); meshLayout->addWidget(meshInfo); auto* zoomControls = new QHBoxLayout; auto* zoomIn = new QPushButton("Zoom +"); auto* zoomOut = new QPushButton("Zoom −"); auto* zoomReset = new QPushButton("Reset view"); zoomControls->addWidget(zoomIn); zoomControls->addWidget(zoomOut); zoomControls->addWidget(zoomReset); meshLayout->addLayout(zoomControls); meshLayout->addStretch();
  auto* meshDock = new QDockWidget("Mesh", this); meshDock->setWidget(meshPanel); addDockWidget(Qt::RightDockWidgetArea, meshDock); meshDock->hide();
  auto panel = [](const QString& text) { auto* label = new QLabel(text); label->setWordWrap(true); auto* holder = new QWidget; auto* box = new QVBoxLayout(holder); box->addWidget(label); box->addStretch(); return holder; };
  auto* fluidPanel = new QWidget; auto* fluidLayout = new QFormLayout(fluidPanel); auto* density = new CompactDoubleSpinBox; auto* viscosity = new CompactDoubleSpinBox;
  density->setRange(1e-12, 1e9); density->setDecimals(5); density->setMinimumFractionDigits(1); density->setValue(1000.0); viscosity->setRange(0.0, 1e6); viscosity->setDecimals(15); viscosity->setMinimumFractionDigits(1); viscosity->setValue(1e-6);
  fluidLayout->addRow("Density ρ [kg/m³]", density); fluidLayout->addRow("Kinematic viscosity ν [m²/s]", viscosity);
  auto* fluidDock = new QDockWidget("Fluid properties", this); fluidDock->setWidget(fluidPanel); addDockWidget(Qt::RightDockWidgetArea, fluidDock); fluidDock->hide();
  auto* boundaryPanel = new QWidget; auto* boundaryLayout = new QVBoxLayout(boundaryPanel);
  auto* boundaryHelp = new QLabel("Boundary workflow: create patches, Ctrl-click boundary cells in the grid to select their external faces and assign them to a patch, then assign a condition to each patch."); boundaryHelp->setWordWrap(true); boundaryLayout->addWidget(boundaryHelp);
  auto* boundaryTabs = new QTabWidget; auto* patchPage = new QWidget; auto* patchLayout = new QVBoxLayout(patchPage);
  auto* patchList = new QTableWidget(0, 2); patchList->setHorizontalHeaderLabels({"Patch", "Faces assigned"}); patchLayout->addWidget(patchList);
  auto* newPatch = new QLineEdit; newPatch->setPlaceholderText("New patch name, e.g. inlet"); auto* createPatch = new QPushButton("Create patch"); patchLayout->addWidget(newPatch); patchLayout->addWidget(createPatch);
  boundaryTabs->addTab(patchPage, "1. Patches");
  auto* assignmentPage = new QWidget; auto* assignmentLayout = new QVBoxLayout(assignmentPage);
  auto* assignmentTabs = new QTabWidget;
  auto* boundaryTable = new QTableWidget(0, 4); auto* assignedTable = new QTableWidget(0, 4);
  for (auto* t : {boundaryTable, assignedTable}) { t->setHorizontalHeaderLabels({"Cell", "Face", "Patch", "Condition"}); t->setSelectionBehavior(QAbstractItemView::SelectRows); t->setSelectionMode(QAbstractItemView::ExtendedSelection); t->setSortingEnabled(true); }
  assignmentTabs->addTab(boundaryTable, "Unassigned (0)"); assignmentTabs->addTab(assignedTable, "Assigned (0)"); assignmentLayout->addWidget(assignmentTabs);
  auto* patchName = new QComboBox; assignmentLayout->addWidget(patchName); auto* assignPatch = new QPushButton("Assign selected faces to chosen patch"); auto* clearFaceSelection = new QPushButton("Clear face selection"); assignmentLayout->addWidget(assignPatch); assignmentLayout->addWidget(clearFaceSelection); boundaryTabs->addTab(assignmentPage, "2. Face assignment");
  auto* unassignPatch = new QPushButton("Unassign selected faces"); assignmentLayout->addWidget(unassignPatch);
  auto* conditionPage=new QWidget;auto* conditionLayout=new QVBoxLayout(conditionPage);
  auto* conditionTable=new QTableWidget(0,3);conditionTable->setHorizontalHeaderLabels({"Patch","Boundary types","Fixed values"});conditionLayout->addWidget(conditionTable);
  auto* velocityType=new QComboBox;auto* pressureType=new QComboBox;
  for(auto* type:{velocityType,pressureType})type->addItems({"Fixed value","Zero gradient"});
  pressureType->setCurrentIndex(1);
  auto* bcValues=new QWidget;auto* bcValueForm=new QFormLayout(bcValues);
  auto* inletU=new CompactDoubleSpinBox;auto* inletV=new CompactDoubleSpinBox;auto* outletP=new CompactDoubleSpinBox;
  for(auto* spin:{inletU,inletV,outletP}){spin->setDecimals(12);spin->setRange(-1e9,1e9);}
  bcValueForm->addRow("Velocity boundary type",velocityType);
  bcValueForm->addRow("u [m/s]",inletU);bcValueForm->addRow("v [m/s]",inletV);
  bcValueForm->addRow("Pressure boundary type",pressureType);bcValueForm->addRow("p [Pa]",outletP);
  outletP->setEnabled(false);
  connect(velocityType,&QComboBox::currentIndexChanged,this,[inletU,inletV](int index){inletU->setEnabled(index==0);inletV->setEnabled(index==0);});
  connect(pressureType,&QComboBox::currentIndexChanged,this,[outletP](int index){outletP->setEnabled(index==0);});
  conditionLayout->addWidget(bcValues);auto* setCondition=new QPushButton("Set conditions for selected patch");conditionLayout->addWidget(setCondition);boundaryTabs->addTab(conditionPage,"3. Patch conditions");
  connect(conditionTable,&QTableWidget::currentCellChanged,this,[conditionTable,velocityType,pressureType,inletU,inletV,outletP](int row,int,int,int){
    if(row<0||!conditionTable->item(row,1)||conditionTable->item(row,1)->text()=="Not set")return;
    const auto bc=parsePatchConditions(conditionTable->item(row,1)->text()+" ("+conditionTable->item(row,2)->text()+")");
    velocityType->setCurrentIndex(bc.fixedVelocity?0:1);pressureType->setCurrentIndex(bc.fixedPressure?0:1);
    inletU->setValue(bc.u);inletV->setValue(bc.v);outletP->setValue(bc.p);
  });
  boundaryLayout->addWidget(boundaryTabs);
  auto boundaryColours = std::make_shared<std::unordered_map<int, QColor>>();
  auto* boundaryDock = new QDockWidget("Boundary conditions", this); boundaryDock->setWidget(boundaryPanel); addDockWidget(Qt::RightDockWidgetArea, boundaryDock); boundaryDock->hide();
  auto* initialPanel = new QWidget; auto* initialLayout = new QFormLayout(initialPanel); auto* initialU = new CompactDoubleSpinBox; auto* initialV = new CompactDoubleSpinBox; auto* initialP = new CompactDoubleSpinBox;
  for (auto* spin : {initialU, initialV, initialP}) { spin->setRange(-1e9, 1e9); spin->setDecimals(8); spin->setMinimumFractionDigits(1); }
  initialLayout->addRow("Initial u [m/s]", initialU); initialLayout->addRow("Initial v [m/s]", initialV); initialLayout->addRow("Initial p [Pa]", initialP);
  auto* initialDock = new QDockWidget("Initial conditions", this); initialDock->setWidget(initialPanel); addDockWidget(Qt::RightDockWidgetArea, initialDock); initialDock->hide();
  auto* solverPanel = new QWidget; auto* solverLayout = new QFormLayout(solverPanel); auto* dt = new CompactDoubleSpinBox; auto* outputInterval = new QSpinBox; auto* tolerance = new CompactDoubleSpinBox; auto* iterations = new QSpinBox; auto* linearIterations=new QSpinBox;
  auto* startMode=new QComboBox; startMode->addItems({"Initial conditions", "Saved time step"});
  auto* resumeStep=new QComboBox; resumeStep->setModel(savedStep->model()); resumeStep->setEnabled(false);
  connect(startMode,&QComboBox::currentIndexChanged,this,[resumeStep](int index){resumeStep->setEnabled(index==1);});
  solverLayout->addRow("Start from",startMode); solverLayout->addRow("Saved time step",resumeStep);
  solverLayout->addRow(new QLabel("Maximum time steps is the number of steps to run."));
  dt->setRange(1e-12, 1e6); dt->setDecimals(15); dt->setValue(1e-3); outputInterval->setRange(1,100000);outputInterval->setValue(10);tolerance->setRange(1e-12,1.0);tolerance->setValue(1e-7);tolerance->setDecimals(12); iterations->setRange(1, 100000); iterations->setValue(30);linearIterations->setRange(10,100000);linearIterations->setValue(300);
  solverLayout->addRow("Time step dt [s]", dt); solverLayout->addRow("Save every N time steps",outputInterval);solverLayout->addRow("Continuity tolerance",tolerance); solverLayout->addRow("Maximum time steps", iterations);solverLayout->addRow("Max pressure iterations",linearIterations); auto* validateCase=new QPushButton("Validate case");auto* runSimulation=new QPushButton("Run simulation");auto* cancelSimulation=new QPushButton("Cancel run");cancelSimulation->setEnabled(false);solverLayout->addRow(validateCase);solverLayout->addRow(runSimulation);solverLayout->addRow(cancelSimulation);
  auto cancelRequested=std::make_shared<std::atomic_bool>(false);
  auto* solverDock = new QDockWidget("Solver controls", this); solverDock->setWidget(solverPanel); addDockWidget(Qt::RightDockWidgetArea, solverDock); solverDock->hide();
  auto* resultsPanel=new QWidget;auto* resultsLayout=new QVBoxLayout(resultsPanel);auto* resultVariable=new QComboBox;resultVariable->addItems({"Pressure", "U velocity", "V velocity", "Velocity magnitude"});auto* showResult=new QPushButton("Show saved field");resultsLayout->addWidget(new QLabel("Saved solution fields"));resultsLayout->addWidget(savedStep);resultsLayout->addWidget(resultVariable);resultsLayout->addWidget(showResult);resultsLayout->addWidget(panel("Select a saved step and field. Save case includes results for reopening. The single colour scale is shown beside the mesh; red is maximum and blue is minimum."));auto* resultsDock = new QDockWidget("Results", this); resultsDock->setWidget(resultsPanel); addDockWidget(Qt::RightDockWidgetArea, resultsDock); resultsDock->hide();
  auto* scaleControls=new QWidget;auto* scaleForm=new QFormLayout(scaleControls);
  auto* scaleMinimum=new QLineEdit;auto* scaleMaximum=new QLineEdit;
  scaleMinimum->setPlaceholderText("Field minimum");scaleMaximum->setPlaceholderText("Field maximum");
  scaleForm->addRow("Colour scale minimum",scaleMinimum);scaleForm->addRow("Colour scale maximum",scaleMaximum);
  auto* applyScale=new QPushButton("Apply colour scale");auto* resetScale=new QPushButton("Reset to field min/max");
  scaleForm->addRow(applyScale);scaleForm->addRow(resetScale);resultsLayout->insertWidget(4,scaleControls);
  auto* vectorControls=new QWidget; auto* vectorForm=new QFormLayout(vectorControls);
  auto* showVectors=new QCheckBox("Show velocity vectors");
  auto* vectorSize=new QDoubleSpinBox; vectorSize->setRange(.1,50); vectorSize->setValue(2); vectorSize->setSingleStep(.5);
  auto* vectorStride=new QSpinBox; vectorStride->setRange(1,1000); vectorStride->setValue(1);
  vectorForm->addRow(showVectors);
  vectorForm->addRow("Arrow size (cell widths)",vectorSize);
  vectorForm->addRow("Every N cells (each direction)",vectorStride);
  vectorSize->setToolTip("Maximum arrow length in units of the smaller cell dimension. Other arrows scale with speed.");
  resultsLayout->insertWidget(4,vectorControls);
  auto updateVectors=[viewer,showVectors,vectorSize,vectorStride]{
    viewer->configureVectors(showVectors->isChecked(),vectorSize->value(),vectorStride->value());
  };
  connect(showVectors,&QCheckBox::toggled,this,[updateVectors,showResult](bool checked){updateVectors();if(checked)showResult->click();});
  connect(vectorSize,&QDoubleSpinBox::valueChanged,this,[updateVectors](double){updateVectors();});
  connect(vectorStride,&QSpinBox::valueChanged,this,[updateVectors](int){updateVectors();});
  auto syncScale=[viewer,scaleMinimum,scaleMaximum]{
    scaleMinimum->setText(QString::number(viewer->scaleMinimum(),'f',5));
    scaleMaximum->setText(QString::number(viewer->scaleMaximum(),'f',5));
  };
  connect(applyScale,&QPushButton::clicked,this,[this,viewer,scaleMinimum,scaleMaximum]{
    if(!viewer->hasScalarField()){QMessageBox::information(this,"Colour scale","Show a saved field first.");return;}
    bool lowOk=false,highOk=false;const double low=scaleMinimum->text().toDouble(&lowOk),high=scaleMaximum->text().toDouble(&highOk);
    if(!lowOk||!highOk||!std::isfinite(low)||!std::isfinite(high)||low>=high||!std::isfinite(high-low)){
      QMessageBox::warning(this,"Colour scale","Enter finite numbers with minimum less than maximum.");return;
    }
    viewer->setScalarRange(low,high);
  });
  connect(resetScale,&QPushButton::clicked,this,[this,viewer,syncScale]{
    if(!viewer->hasScalarField()){QMessageBox::information(this,"Colour scale","Show a saved field first.");return;}
    viewer->resetScalarRange();syncScale();
  });
  auto* bottom = new QDockWidget("Solver log", this); log_ = new QTextEdit; log_->setReadOnly(true); bottom->setWidget(log_); addDockWidget(Qt::BottomDockWidgetArea, bottom);
  auto* residualDock = new QDockWidget("Residual plot", this);
  auto* residualPanel = new QWidget; auto* residualLayout = new QVBoxLayout(residualPanel);
  auto* residualLegend = new QHBoxLayout;
  auto* residualPlot = new ResidualPlot;
  const char* residualNames[] = {"du", "dv", "Maximum divergence"};
  const char* residualColours[] = {"#ffa500", "#00dcff", "#64e664"};
  for(int series=0;series<3;++series) {
    auto* check = new QCheckBox(residualNames[series]); check->setChecked(true);
    auto* swatch = new QLabel; swatch->setFixedSize(20, 4);
    swatch->setStyleSheet(QString("background-color: %1;").arg(residualColours[series]));
    residualLegend->addWidget(swatch); residualLegend->addWidget(check);
    connect(check,&QCheckBox::toggled,residualPlot,[residualPlot,series](bool checked){residualPlot->setSeriesVisible(series,checked);});
  }
  residualLegend->addStretch(); residualLayout->addLayout(residualLegend); residualLayout->addWidget(residualPlot);
  residualDock->setWidget(residualPanel);
  addDockWidget(Qt::BottomDockWidgetArea, residualDock);
  connect(add, &QPushButton::clicked, this, [table] { addBlockRow(table); });
  connect(clearFaceSelection, &QPushButton::clicked, viewer, &MeshView::clearFaceSelection);
  connect(zoomIn, &QPushButton::clicked, viewer, &MeshView::zoomIn); connect(zoomOut, &QPushButton::clicked, viewer, &MeshView::zoomOut); connect(zoomReset, &QPushButton::clicked, viewer, &MeshView::resetView);
  connect(remove, &QPushButton::clicked, this, [table] { const int row = table->currentRow(); if (row >= 0) table->removeRow(row); });
  connect(generate, &QPushButton::clicked, this, [this, table, dx, dy, viewer, meshInfo, boundaryTable, assignedTable, assignmentTabs, boundaryColours, currentMesh, latestFields, savedFields, savedStep] {
    try {
      cfd::Domain domain;
      for (int row = 0; row < table->rowCount(); ++row) {
        auto get = [table, row](int col) { auto* item = table->item(row, col); if (!item) throw std::invalid_argument("Every block field is required"); return item->text(); };
        domain.addBlock({get(0).toStdString(), get(1).toDouble(), get(2).toDouble(), get(3).toDouble(), get(4).toDouble()});
      }
      cfd::CartesianMesh mesh(domain, dx->value(), dy->value());
      *currentMesh=mesh; latestFields->reset();savedFields->clear();savedStep->clear();
      viewer->setMesh(mesh);
      boundaryTable->setSortingEnabled(false); assignedTable->setSortingEnabled(false);
      boundaryTable->setRowCount(0);
      assignedTable->setRowCount(0); boundaryColours->clear(); viewer->setBoundaryColours({});
      for (const auto& face : mesh.externalFaces()) {
        const int row = boundaryTable->rowCount(); boundaryTable->insertRow(row);
        QString side; switch (face.direction) { case cfd::Direction::West: side="West"; break; case cfd::Direction::East: side="East"; break; case cfd::Direction::South: side="South"; break; case cfd::Direction::North: side="North"; break; }
        boundaryTable->setItem(row, 0, new NumericItem(face.cell)); boundaryTable->setItem(row, 1, cell(side)); boundaryTable->setItem(row, 2, cell("Unassigned")); boundaryTable->setItem(row, 3, cell("Unassigned"));
      }
      assignmentTabs->setTabText(0, QString("Unassigned (%1)").arg(boundaryTable->rowCount())); assignmentTabs->setTabText(1, "Assigned (0)");
      boundaryTable->setSortingEnabled(true); assignedTable->setSortingEnabled(true);
      meshInfo->setText(QString("Mesh generated\n\nActive pressure cells: %1\nExternal boundary faces: %2\n\ndx = %3\ndy = %4\n\nThe centre viewer supports scroll-to-zoom and drag-to-pan.")
                        .arg(mesh.cellCount()).arg(mesh.externalFaces().size()).arg(dx->value()).arg(dy->value()));
      log_->append(QString("Mesh valid: %1 active cells; %2 external faces.").arg(mesh.cellCount()).arg(mesh.externalFaces().size()));
      QMessageBox::information(this, "Geometry valid", QString("Generated %1 active cells.\nShared block faces are internal connections.").arg(mesh.cellCount()));
    } catch (const std::exception& error) { QMessageBox::critical(this, "Geometry error", error.what()); }
  });
  connect(assignPatch, &QPushButton::clicked, this, [this, boundaryTable, assignedTable, assignmentTabs, patchName, boundaryColours, viewer, patchList, conditionTable] {
    const QString name = patchName->currentText().trimmed(); const auto rows = boundaryTable->selectionModel()->selectedRows(); const auto assignedRows = assignedTable->selectionModel()->selectedRows();
    if (name.isEmpty() || (rows.empty() && assignedRows.empty())) { QMessageBox::warning(this, "Boundary assignment", "Choose a patch and select at least one face row."); return; }
    QString patchSpec="Not set";for(int r=0;r<conditionTable->rowCount();++r)if(conditionTable->item(r,0)->text()==name&&conditionTable->item(r,1)->text()!="Not set")patchSpec=conditionTable->item(r,1)->text()+" ("+conditionTable->item(r,2)->text()+")";
    bool patchExists=false; for(int r=0;r<patchList->rowCount();++r)if(patchList->item(r,0)&&patchList->item(r,0)->text()==name)patchExists=true;
    if(!patchExists){QMessageBox::warning(this,"Boundary assignment","Create the patch first in the Patches tab.");return;}
    boundaryTable->setSortingEnabled(false); assignedTable->setSortingEnabled(false);
    const std::array<QColor, 8> palette{QColor("#E6194B"), QColor("#3CB44B"), QColor("#4363D8"), QColor("#F58231"), QColor("#911EB4"), QColor("#42D4F4"), QColor("#F032E6"), QColor("#BFEF45")};
    int patchIndex=0; for(int r=0;r<patchList->rowCount();++r)if(patchList->item(r,0)->text()==name){patchIndex=r;break;} const QColor colour=palette[patchIndex%palette.size()];
    QVector<int> removeRows; for (const auto& index : rows) removeRows.push_back(index.row()); std::sort(removeRows.begin(), removeRows.end(), std::greater<int>());
    for (int row : removeRows) { const int target = assignedTable->rowCount(); assignedTable->insertRow(target); const int cellId = boundaryTable->item(row, 0)->text().toInt(); const QString side = boundaryTable->item(row, 1)->text();
      for (int col=0; col<4; ++col) { QString value = boundaryTable->item(row,col)->text(); if(col==2)value=name; if(col==3)value=patchSpec; assignedTable->setItem(target,col,col==0?static_cast<QTableWidgetItem*>(new NumericItem(value.toInt())):cell(value)); }
      const int direction = side=="West"?0:side=="East"?1:side=="South"?2:3; (*boundaryColours)[cellId*4+direction]=colour; boundaryTable->removeRow(row); }
    for (const auto& index : assignedRows) { const int row=index.row(); auto* cellItem=assignedTable->item(row,0); auto* faceItem=assignedTable->item(row,1); if(!cellItem||!faceItem)continue; assignedTable->item(row,2)->setText(name); assignedTable->item(row,3)->setText(patchSpec); const QString side=faceItem->text(); const int direction=side=="West"?0:side=="East"?1:side=="South"?2:3; (*boundaryColours)[cellItem->text().toInt()*4+direction]=colour; }
    boundaryTable->setSortingEnabled(true); assignedTable->setSortingEnabled(true); viewer->setBoundaryColours(*boundaryColours); assignmentTabs->setTabText(0, QString("Unassigned (%1)").arg(boundaryTable->rowCount())); assignmentTabs->setTabText(1, QString("Assigned (%1)").arg(assignedTable->rowCount()));
    for(int r=0;r<patchList->rowCount();++r) { int count=0; const QString patch=patchList->item(r,0)->text(); for(int a=0;a<assignedTable->rowCount();++a) if(assignedTable->item(a,2)->text()==patch) ++count; patchList->item(r,1)->setText(QString::number(count)); }
    statusBar()->showMessage(QString("Assigned/reassigned %1 face(s) to patch '%2'.").arg(rows.size()+assignedRows.size()).arg(name));
  });
  connect(unassignPatch, &QPushButton::clicked, this, [this, boundaryTable, assignedTable, assignmentTabs, boundaryColours, viewer, patchList] {
    const auto rows=assignedTable->selectionModel()->selectedRows(); if(rows.empty()){QMessageBox::warning(this,"Unassign faces","Select one or more rows in the Assigned tab.");return;} QVector<int> removeRows;for(const auto& index:rows)removeRows.push_back(index.row());std::sort(removeRows.begin(),removeRows.end(),std::greater<int>());
    boundaryTable->setSortingEnabled(false); assignedTable->setSortingEnabled(false);
    for(int row:removeRows){const int target=boundaryTable->rowCount();boundaryTable->insertRow(target);const int cellId=assignedTable->item(row,0)->text().toInt();const QString side=assignedTable->item(row,1)->text();for(int col=0;col<4;++col){const QString value=col>=2?"Unassigned":assignedTable->item(row,col)->text();boundaryTable->setItem(target,col,col==0?static_cast<QTableWidgetItem*>(new NumericItem(value.toInt())):cell(value));}const int direction=side=="West"?0:side=="East"?1:side=="South"?2:3;boundaryColours->erase(cellId*4+direction);assignedTable->removeRow(row);}
    for(int r=0;r<patchList->rowCount();++r){int count=0;const QString patch=patchList->item(r,0)->text();for(int a=0;a<assignedTable->rowCount();++a)if(assignedTable->item(a,2)->text()==patch)++count;patchList->item(r,1)->setText(QString::number(count));}boundaryTable->setSortingEnabled(true);assignedTable->setSortingEnabled(true);viewer->setBoundaryColours(*boundaryColours);assignmentTabs->setTabText(0,QString("Unassigned (%1)").arg(boundaryTable->rowCount()));assignmentTabs->setTabText(1,QString("Assigned (%1)").arg(assignedTable->rowCount()));statusBar()->showMessage(QString("Unassigned %1 face(s).").arg(rows.size()));
  });
  connect(createPatch, &QPushButton::clicked, this, [this, newPatch, patchName, patchList, conditionTable] {
    const QString name=newPatch->text().trimmed(); if(name.isEmpty()) { QMessageBox::warning(this,"Patch creation","Enter a patch name."); return; }
    for(int r=0;r<patchList->rowCount();++r) if(patchList->item(r,0)->text()==name) { QMessageBox::warning(this,"Patch creation","That patch already exists."); return; }
    const int r=patchList->rowCount(); patchList->insertRow(r); patchList->setItem(r,0,cell(name)); patchList->setItem(r,1,cell("0")); patchName->addItem(name); const int cr=conditionTable->rowCount(); conditionTable->insertRow(cr); conditionTable->setItem(cr,0,cell(name)); conditionTable->setItem(cr,1,cell("Not set")); conditionTable->setItem(cr,2,cell("—")); newPatch->clear();
  });
  connect(setCondition,&QPushButton::clicked,this,[this,conditionTable,velocityType,pressureType,assignedTable,inletU,inletV,outletP]{
    const int row=conditionTable->currentRow();if(row<0){QMessageBox::warning(this,"Patch conditions","Select a patch row first.");return;}
    const PatchConditions bc{velocityType->currentIndex()==0,pressureType->currentIndex()==0,inletU->value(),inletV->value(),outletP->value()};
    conditionTable->item(row,1)->setText(bc.types());conditionTable->item(row,2)->setText(bc.values());
    const QString name=conditionTable->item(row,0)->text();
    for(int r=0;r<assignedTable->rowCount();++r)if(assignedTable->item(r,2)->text()==name)assignedTable->item(r,3)->setText(bc.types()+" ("+bc.values()+")");
    statusBar()->showMessage("Boundary conditions assigned to patch '"+name+"'.");
  });
  connect(validateCase, &QPushButton::clicked, this, [this, boundaryTable, assignedTable, conditionTable, dt, outputInterval, tolerance] { QStringList errors; if(boundaryTable->rowCount())errors<<QString("%1 external faces have no patch.").arg(boundaryTable->rowCount()); for(int r=0;r<conditionTable->rowCount();++r)if(conditionTable->item(r,1)->text()=="Not set")errors<<("Patch '"+conditionTable->item(r,0)->text()+"' has no boundary condition."); if(dt->value()<=0||outputInterval->value()<=0||tolerance->value()<=0)errors<<"Solver controls must be positive."; if(errors.empty())QMessageBox::information(this,"Case validation",QString("Case is structurally ready for a solver run (%1 assigned faces).").arg(assignedTable->rowCount()));else QMessageBox::warning(this,"Case validation",errors.join('\n')); });
  connect(cancelSimulation,&QPushButton::clicked,this,[this,cancelRequested]{cancelRequested->store(true);statusBar()->showMessage("Cancellation requested; stopping after the current time step.");});
  connect(runSimulation, &QPushButton::clicked, this, [this, currentMesh, latestFields, boundaryTable, assignedTable, density, viscosity, dt, outputInterval, tolerance, iterations, linearIterations, initialU, initialV, initialP, runSimulation, cancelSimulation, cancelRequested, savedFields, savedStep, startMode, resumeStep, residualPlot] {
    if(!*currentMesh){QMessageBox::warning(this,"Run simulation","Generate a mesh first.");return;} if(boundaryTable->rowCount()){QMessageBox::warning(this,"Run simulation","Assign every external face to a patch first.");return;}
    cancelRequested->store(false);runSimulation->setEnabled(false);cancelSimulation->setEnabled(true);std::optional<cfd::Fields> produced, lastCompleted;
    const int resumeIndex=startMode->currentIndex()==1?resumeStep->currentIndex():-1;
    if(startMode->currentIndex()==1 && (resumeIndex<0 || resumeIndex>=static_cast<int>(savedFields->size()))){runSimulation->setEnabled(true);cancelSimulation->setEnabled(false);QMessageBox::warning(this,"Run simulation","Select a saved time step first.");return;}
    if(resumeIndex>=0 && resumeIndex+1<static_cast<int>(savedFields->size()) && QMessageBox::question(this,"Resume simulation","Later saved fields will be replaced by the resumed run. Continue?")!=QMessageBox::Yes){runSimulation->setEnabled(true);cancelSimulation->setEnabled(false);return;}
    const int startStep=resumeIndex>=0?savedFields->at(resumeIndex).step:0;
    const double startTime=resumeIndex>=0?savedFields->at(resumeIndex).time:0;
    int lastStep=startStep;double lastTime=startTime;
    auto retain=[&](const cfd::Fields& f,int step,double time){
      if(!savedFields->empty()&&savedFields->back().step==step)return;
      savedFields->push_back({step,time,f});
      savedStep->addItem(QString("Step %1 — t=%2 s").arg(step).arg(time,0,'g',12));
      savedStep->setCurrentIndex(savedStep->count()-1);
    };
    try { cfd::BoundarySet bcs; std::vector<std::pair<QString,cfd::BoundaryPatch>> patches; auto patchFor=[&](const QString& name)->cfd::BoundaryPatch&{for(auto& item:patches)if(item.first==name)return item.second;patches.emplace_back(name,cfd::BoundaryPatch{name.toStdString(),{},{cfd::BCType::ZeroGradient,0},{cfd::BCType::ZeroGradient,0},{cfd::BCType::ZeroGradient,0}});return patches.back().second;};
      for(int r=0;r<assignedTable->rowCount();++r){const int cellId=assignedTable->item(r,0)->text().toInt();const QString side=assignedTable->item(r,1)->text();const QString patch=assignedTable->item(r,2)->text();const QString spec=assignedTable->item(r,3)->text();auto& p=patchFor(patch);const int q=side=="West"?0:side=="East"?1:side=="South"?2:3;p.faces.push_back({cellId,static_cast<cfd::Direction>(q)});if(spec=="Not set")throw std::runtime_error("Assign velocity and pressure boundary types to every patch first.");const auto bc=parsePatchConditions(spec);p.u={bc.fixedVelocity?cfd::BCType::FixedValue:cfd::BCType::ZeroGradient,bc.u};p.v={bc.fixedVelocity?cfd::BCType::FixedValue:cfd::BCType::ZeroGradient,bc.v};p.p={bc.fixedPressure?cfd::BCType::FixedValue:cfd::BCType::ZeroGradient,bc.p};}
      for(auto& item:patches)bcs.add(std::move(item.second));cfd::Fluid fluid{density->value(),viscosity->value()};cfd::SolverControls controls;controls.dt=dt->value();controls.endTime=dt->value()*iterations->value();controls.continuityTolerance=tolerance->value();controls.maxSteps=iterations->value();controls.maxLinearIterations=linearIterations->value();controls.linearTolerance=1e-6;if(resumeIndex>=0) { produced=savedFields->at(resumeIndex).fields; savedFields->erase(savedFields->begin()+resumeIndex+1,savedFields->end()); while(savedStep->count()>resumeIndex+1)savedStep->removeItem(savedStep->count()-1); } else { produced.emplace(**currentMesh,initialP->value(),initialU->value(),initialV->value()); savedFields->clear(); savedStep->clear(); }cfd::NavierStokesSolver solver(**currentMesh,bcs,fluid,controls);log_->clear();residualPlot->clear();solver.run(*produced,[&,this](const cfd::Fields& f,const cfd::Diagnostics& d){lastStep=startStep+d.step;lastTime=startTime+d.time;lastCompleted=f;residualPlot->append(lastStep,d.uResidual,d.vResidual,d.maxDivergence);if(d.step%outputInterval->value()==0)retain(f,lastStep,lastTime);log_->append(QString("step %1  t=%2  du=%3  dv=%4  div=%5  mass=%6  Co=%7").arg(lastStep).arg(lastTime).arg(d.uResidual).arg(d.vResidual).arg(d.maxDivergence).arg(d.massImbalance).arg(d.courant));QCoreApplication::processEvents(QEventLoop::AllEvents,10);},cancelRequested.get());const bool cancelled=cancelRequested->load();if(lastStep>startStep)retain(*produced,lastStep,lastTime);*latestFields=std::move(*produced);runSimulation->setEnabled(true);cancelSimulation->setEnabled(false);if(cancelled)QMessageBox::information(this,"Simulation cancelled","The run was cancelled. The latest partial pressure and velocity fields are available in Results.");else QMessageBox::information(this,"Simulation complete","Latest pressure and velocity fields are available in Results.");
    }catch(const std::exception& e){if(lastCompleted){retain(*lastCompleted,lastStep,lastTime);*latestFields=std::move(*lastCompleted);}runSimulation->setEnabled(true);cancelSimulation->setEnabled(false);QMessageBox::warning(this,"Simulation stopped",QString("%1\n\nThe latest partial field state has been retained and can be viewed in Results.").arg(e.what()));}
  });
  connect(showResult, &QPushButton::clicked, this, [this, savedFields, savedStep, viewer, resultVariable, syncScale] { const int index=savedStep->currentIndex();if(index<0||index>=static_cast<int>(savedFields->size())){QMessageBox::warning(this,"Results","Run a simulation or open a case containing saved results first.");return;}const auto& f=savedFields->at(index).fields;const QString variable=resultVariable->currentText();std::vector<double> values; if(variable=="Pressure")values=f.p;else if(variable=="U velocity")values=f.u;else if(variable=="V velocity")values=f.v;else{values.resize(f.u.size());for(size_t i=0;i<values.size();++i)values[i]=std::hypot(f.u[i],f.v[i]);}viewer->setVelocityVectors(f.u,f.v);viewer->setScalarField(std::move(values),variable);syncScale(); });
  viewer->setFaceSelectionHandler([this, boundaryTable, assignedTable](std::vector<int> selected) { auto select=[&](QTableWidget* table){table->clearSelection();int faces=0;for(int r=0;r<table->rowCount();++r){const auto* cellItem=table->item(r,0);const auto* faceItem=table->item(r,1);if(!cellItem||!faceItem)continue;const QString side=faceItem->text();const int direction=side=="West"?0:side=="East"?1:side=="South"?2:3;const int key=cellItem->text().toInt()*4+direction;if(std::find(selected.begin(),selected.end(),key)!=selected.end()){table->selectionModel()->select(table->model()->index(r,0),QItemSelectionModel::Select|QItemSelectionModel::Rows);++faces;}}return faces;}; const int faces=select(boundaryTable)+select(assignedTable); statusBar()->showMessage(QString("Selected %1 external boundary face(s). You can reassign selected assigned faces directly.").arg(faces)); });
  connect(tree, &QTreeWidget::itemClicked, this, [this, geometryDock, meshDock, fluidDock, boundaryDock, initialDock, solverDock, resultsDock, viewer](QTreeWidgetItem* item, int) {
    const std::vector<QDockWidget*> docks{geometryDock, meshDock, fluidDock, boundaryDock, initialDock, solverDock, resultsDock};
    for (auto* dock : docks) dock->hide();
    if (item->text(0) == "Geometry") {
      geometryDock->show(); geometryDock->raise();
      statusBar()->showMessage("Geometry: define aligned rectangular blocks, then choose dx/dy.");
    } else if (item->text(0) == "Mesh") {
      meshDock->show(); meshDock->raise(); viewer->setFocus();
      statusBar()->showMessage("Mesh: inspect active cells and external boundary faces in the central viewer.");
    } else if (item->text(0) == "Fluid") { fluidDock->show(); fluidDock->raise(); statusBar()->showMessage("Fluid: set density and kinematic viscosity.");
    } else if (item->text(0) == "Boundaries") { boundaryDock->show(); boundaryDock->raise(); statusBar()->showMessage("Boundaries: configure conditions on external faces.");
    } else if (item->text(0) == "Initial conditions") { initialDock->show(); initialDock->raise(); statusBar()->showMessage("Initial conditions: choose uniform starting fields.");
    } else if (item->text(0) == "Solver") { solverDock->show(); solverDock->raise(); statusBar()->showMessage("Solver: choose time-step and nonlinear iteration controls.");
    } else if (item->text(0) == "Results") { resultsDock->show(); resultsDock->raise(); statusBar()->showMessage("Results: browse saved simulation frames."); }
  });
  auto currentCasePath=std::make_shared<QString>();
  auto saveProject=std::make_shared<std::function<bool(const QString&)>>();
  *saveProject=[this,table,dx,dy,density,viscosity,initialU,initialV,initialP,dt,outputInterval,tolerance,iterations,patchList,conditionTable,assignedTable,savedFields,linearIterations](const QString& path){
    QJsonObject root{{"formatVersion",1}};QJsonArray blocks;for(int r=0;r<table->rowCount();++r){if(!table->item(r,0))continue;blocks.append(QJsonObject{{"id",table->item(r,0)->text()},{"x",table->item(r,1)->text().toDouble()},{"y",table->item(r,2)->text().toDouble()},{"width",table->item(r,3)->text().toDouble()},{"height",table->item(r,4)->text().toDouble()}});}root["blocks"]=blocks;root["mesh"]=QJsonObject{{"dx",dx->value()},{"dy",dy->value()}};root["fluid"]=QJsonObject{{"density",density->value()},{"kinematicViscosity",viscosity->value()}};root["initial"]=QJsonObject{{"u",initialU->value()},{"v",initialV->value()},{"p",initialP->value()}};root["solver"]=QJsonObject{{"dt",dt->value()},{"saveEverySteps",outputInterval->value()},{"continuityTolerance",tolerance->value()},{"maxSteps",iterations->value()},{"maxPressureIterations",linearIterations->value()}};QJsonArray patches;for(int r=0;r<patchList->rowCount();++r){const QString name=patchList->item(r,0)->text();QJsonObject patch{{"name",name}};for(int c=0;c<conditionTable->rowCount();++c)if(conditionTable->item(c,0)->text()==name){patch["condition"]=conditionTable->item(c,1)->text();patch["values"]=conditionTable->item(c,2)->text();}patches.append(patch);}root["patches"]=patches;QJsonArray faces;for(int r=0;r<assignedTable->rowCount();++r)faces.append(QJsonObject{{"cell",assignedTable->item(r,0)->text().toInt()},{"face",assignedTable->item(r,1)->text()},{"patch",assignedTable->item(r,2)->text()},{"condition",assignedTable->item(r,3)->text()}});root["boundaryFaces"]=faces;
    QJsonArray results;for(const auto& snapshot:*savedFields){
      auto array=[](const std::vector<double>& values){QJsonArray a;for(double value:values)a.append(value);return a;};
      const auto& f=snapshot.fields;
      results.append(QJsonObject{{"step",snapshot.step},{"time",snapshot.time},{"p",array(f.p)},{"u",array(f.u)},{"v",array(f.v)},{"uFace",array(f.uFace)},{"vFace",array(f.vFace)}});
    }root["results"]=results;QSaveFile file(path);if(!file.open(QIODevice::WriteOnly)||file.write(QJsonDocument(root).toJson())<0||!file.commit()){QMessageBox::critical(this,"Save case","Could not save project: "+file.errorString());return false;}return true;
  };
  auto* fileMenu=menuBar()->addMenu("File"); auto* newCase=fileMenu->addAction("New"); auto* openCase=fileMenu->addAction("Open case…"); auto* saveCase=fileMenu->addAction("Save"); auto* saveAsCase=fileMenu->addAction("Save As…");
  auto* windowsMenu=menuBar()->addMenu("Windows");
  for(auto* dock:{left,geometryDock,meshDock,fluidDock,boundaryDock,initialDock,solverDock,resultsDock,bottom,residualDock})windowsMenu->addAction(dock->toggleViewAction());
  connect(newCase,&QAction::triggered,this,[this,table,dx,dy,density,viscosity,initialU,initialV,initialP,dt,outputInterval,tolerance,iterations,linearIterations,patchList,conditionTable,assignedTable,boundaryTable,assignmentTabs,patchName,currentMesh,latestFields,savedFields,savedStep,boundaryColours,viewer,currentCasePath]{
    table->setRowCount(0); dx->setValue(.01); dy->setValue(.01);
    density->setValue(1000); viscosity->setValue(1e-6); initialU->setValue(0); initialV->setValue(0); initialP->setValue(0);
    dt->setValue(1e-3); outputInterval->setValue(10); tolerance->setValue(1e-7); iterations->setValue(30); linearIterations->setValue(300);
    patchList->setRowCount(0); conditionTable->setRowCount(0); assignedTable->setRowCount(0); boundaryTable->setRowCount(0); patchName->clear();
    *currentMesh=std::nullopt; latestFields->reset(); savedFields->clear(); savedStep->clear(); boundaryColours->clear(); viewer->clearMesh();
    assignmentTabs->setTabText(0,"Unassigned (0)"); assignmentTabs->setTabText(1,"Assigned (0)"); *currentCasePath={};setWindowTitle("CFD2D — Untitled"); log_->clear(); statusBar()->showMessage("New empty case created.");
  });
  connect(openCase,&QAction::triggered,this,[this,table,dx,dy,density,viscosity,initialU,initialV,initialP,dt,outputInterval,tolerance,iterations,patchList,conditionTable,assignedTable,boundaryTable,assignmentTabs,patchName,currentMesh,latestFields,viewer,boundaryColours,savedFields,savedStep,linearIterations,currentCasePath]{
    const QString path=QFileDialog::getOpenFileName(this,"Open CFD2D case",QString(),"CFD2D project (*.cfd2d)");if(path.isEmpty())return;QFile file(path);if(!file.open(QIODevice::ReadOnly)){QMessageBox::critical(this,"Open case","Could not open project.");return;}QJsonParseError error;const auto document=QJsonDocument::fromJson(file.readAll(),&error);if(error.error!=QJsonParseError::NoError||!document.isObject()||document.object().value("formatVersion").toInt()!=1){QMessageBox::critical(this,"Open case","Invalid or unsupported CFD2D project.");return;}try{const QJsonObject root=document.object();table->setRowCount(0);for(const auto value:root.value("blocks").toArray()){const auto b=value.toObject();const int r=table->rowCount();table->insertRow(r);table->setItem(r,0,cell(b.value("id").toString()));table->setItem(r,1,cell(QString::number(b.value("x").toDouble())));table->setItem(r,2,cell(QString::number(b.value("y").toDouble())));table->setItem(r,3,cell(QString::number(b.value("width").toDouble())));table->setItem(r,4,cell(QString::number(b.value("height").toDouble())));}const auto meshJson=root.value("mesh").toObject();dx->setValue(meshJson.value("dx").toDouble(.01));dy->setValue(meshJson.value("dy").toDouble(.01));const auto fluid=root.value("fluid").toObject();density->setValue(fluid.value("density").toDouble(1000));viscosity->setValue(fluid.value("kinematicViscosity").toDouble(1e-6));const auto initial=root.value("initial").toObject();initialU->setValue(initial.value("u").toDouble());initialV->setValue(initial.value("v").toDouble());initialP->setValue(initial.value("p").toDouble());const auto solver=root.value("solver").toObject();dt->setValue(solver.value("dt").toDouble(.001));outputInterval->setValue(solver.value("saveEverySteps").toInt(10));linearIterations->setValue(solver.value("maxPressureIterations").toInt(300));tolerance->setValue(solver.value("continuityTolerance").toDouble(1e-7));iterations->setValue(solver.value("maxSteps").toInt(solver.value("maxNonlinearIterations").toInt(30)));patchList->setRowCount(0);conditionTable->setRowCount(0);patchName->clear();for(const auto value:root.value("patches").toArray()){const auto p=value.toObject();const QString name=p.value("name").toString();const int r=patchList->rowCount();patchList->insertRow(r);patchList->setItem(r,0,cell(name));patchList->setItem(r,1,cell("0"));const int cr=conditionTable->rowCount();conditionTable->insertRow(cr);conditionTable->setItem(cr,0,cell(name));conditionTable->setItem(cr,1,cell(p.value("condition").toString("Not set")));conditionTable->setItem(cr,2,cell(p.value("values").toString("—")));patchName->addItem(name);}cfd::Domain domain;for(const auto& b:root.value("blocks").toArray()){const auto o=b.toObject();domain.addBlock({o.value("id").toString().toStdString(),o.value("x").toDouble(),o.value("y").toDouble(),o.value("width").toDouble(),o.value("height").toDouble()});}cfd::CartesianMesh mesh(domain,dx->value(),dy->value());*currentMesh=mesh;latestFields->reset();savedFields->clear();savedStep->clear();
      for(const auto value:root.value("results").toArray()){
        const auto entry=value.toObject();cfd::Fields f(mesh);
        auto read=[&](const char* key,std::vector<double>& target){
          const auto a=entry.value(key).toArray();
          if(a.size()!=static_cast<int>(target.size()))throw std::runtime_error("Saved field size does not match mesh.");
          for(int k=0;k<a.size();++k){if(!a[k].isDouble()||!std::isfinite(a[k].toDouble()))throw std::runtime_error("Invalid saved field value.");target[k]=a[k].toDouble();}
        };
        read("p",f.p);read("u",f.u);read("v",f.v);read("uFace",f.uFace);read("vFace",f.vFace);
        const int step=entry.value("step").toInt();const double time=entry.value("time").toDouble();
        savedFields->push_back({step,time,std::move(f)});savedStep->addItem(QString("Step %1 — t=%2 s").arg(step).arg(time,0,'g',12));
      }
      if(!savedFields->empty()){*latestFields=savedFields->back().fields;savedStep->setCurrentIndex(savedStep->count()-1);}
      viewer->setMesh(mesh);boundaryTable->setSortingEnabled(false);assignedTable->setSortingEnabled(false);boundaryTable->setRowCount(0);assignedTable->setRowCount(0);boundaryColours->clear();const auto saved=root.value("boundaryFaces").toArray();QHash<QString,QJsonObject> savedFaces;for(const auto value:saved){const auto f=value.toObject();savedFaces.insert(QString::number(f.value("cell").toInt())+":"+f.value("face").toString(),f);}const std::array<QColor,8> palette{QColor("#E6194B"),QColor("#3CB44B"),QColor("#4363D8"),QColor("#F58231"),QColor("#911EB4"),QColor("#42D4F4"),QColor("#F032E6"),QColor("#BFEF45")};for(const auto& face:mesh.externalFaces()){const QString side=face.direction==cfd::Direction::West?"West":face.direction==cfd::Direction::East?"East":face.direction==cfd::Direction::South?"South":"North";const QString key=QString::number(face.cell)+":"+side;const int q=static_cast<int>(face.direction);if(savedFaces.contains(key)){const auto f=savedFaces.value(key);const int r=assignedTable->rowCount();assignedTable->insertRow(r);assignedTable->setItem(r,0,new NumericItem(face.cell));assignedTable->setItem(r,1,cell(side));assignedTable->setItem(r,2,cell(f.value("patch").toString()));assignedTable->setItem(r,3,cell(f.value("condition").toString()));int index=0;for(int x=0;x<patchList->rowCount();++x)if(patchList->item(x,0)->text()==f.value("patch").toString())index=x;(*boundaryColours)[face.cell*4+q]=palette[index%palette.size()];}else{const int r=boundaryTable->rowCount();boundaryTable->insertRow(r);boundaryTable->setItem(r,0,new NumericItem(face.cell));boundaryTable->setItem(r,1,cell(side));boundaryTable->setItem(r,2,cell("Unassigned"));boundaryTable->setItem(r,3,cell("Unassigned"));}}for(int r=0;r<patchList->rowCount();++r){int n=0;for(int a=0;a<assignedTable->rowCount();++a)if(assignedTable->item(a,2)->text()==patchList->item(r,0)->text())++n;patchList->item(r,1)->setText(QString::number(n));}boundaryTable->setSortingEnabled(true);assignedTable->setSortingEnabled(true);viewer->setBoundaryColours(*boundaryColours);assignmentTabs->setTabText(0,QString("Unassigned (%1)").arg(boundaryTable->rowCount()));assignmentTabs->setTabText(1,QString("Assigned (%1)").arg(assignedTable->rowCount()));for(int r=0;r<conditionTable->rowCount();++r){if(conditionTable->item(r,1)->text()=="Not set")continue;const auto bc=parsePatchConditions(conditionTable->item(r,1)->text()+" ("+conditionTable->item(r,2)->text()+")");conditionTable->item(r,1)->setText(bc.types());conditionTable->item(r,2)->setText(bc.values());}
      for(int r=0;r<assignedTable->rowCount();++r){if(assignedTable->item(r,3)->text()=="Not set")continue;const auto bc=parsePatchConditions(assignedTable->item(r,3)->text());assignedTable->item(r,3)->setText(bc.types()+" ("+bc.values()+")");}
      *currentCasePath=path;setWindowTitle("CFD2D — "+QFileInfo(path).fileName());statusBar()->showMessage("Opened case "+path);}catch(const std::exception& e){QMessageBox::critical(this,"Open case",e.what());}
  });
  connect(saveCase,&QAction::triggered,this,[this,currentCasePath,saveProject,saveAsCase]{
    if(currentCasePath->isEmpty()){saveAsCase->trigger();return;}
    if((*saveProject)(*currentCasePath))statusBar()->showMessage("Saved case to "+*currentCasePath);
  });
  connect(saveAsCase,&QAction::triggered,this,[this,currentCasePath,saveProject]{
    const QString path=QFileDialog::getSaveFileName(this,"Save CFD2D case",*currentCasePath,"CFD2D project (*.cfd2d)");if(path.isEmpty())return;
    if((*saveProject)(path)){*currentCasePath=path;setWindowTitle("CFD2D — "+QFileInfo(path).fileName());statusBar()->showMessage("Saved case to "+path);}
  });
}
